#!/usr/bin/env python3
"""
Standalone, single-threaded, bit-for-bit reproducible numerical verification and
figure-generation suite for Paper 6:
  "Bidirectional Relative-CPL Rigidity, Exact d <= M Obstructions, and
   Fixed-Background Supersymmetric Matrix-QRF Realizations"

Modules:
  S1: Non-Abelian Ward-EOM identity, off-shell BFSS anomaly vs. BMN 1/2-BPS
      restoration (r -> 0 and r in [3, 35]), BMN SO(6)/SO(3) fermion-gap
      dichotomy, Sylvester bosonic tachyonic threshold, D=3 symplectic Yoshida
      Virial-Ward trajectory, and 1-loop Schwinger velocity baseline (D=3,5,9).
  S2: Zero-force BPS Dirac-sea tilt (g-independence, N_BH=2 SO(D) irreducibility,
      N_BH in [2, 8192] fermionic vs. full (D-1)-mode bosonic crossover,
      exterior Z_* dominance, 't Hooft strong-coupling validity window), and
      real-time zero-point-cancelled N_BH=2, D=2 radial infall with K_B & N_r
      convergence and bare vs. dressed dictionary decomposition.
  S3: Forward relative delta_F-CPL uniform localization (500-trial stress test),
      weight-independent rank-1 replacer floor, sharp d < M trine saturation,
      and C^3 cross-branch flooding no-go scan.
  S4: Bidirectional relative-CPL uniform rigidity (C^3 exact 2*sqrt(2) saturation,
      rare-branch uniformity, optimal-tau tradeoff), Universal Full-Rank Effect
      Obstruction, Universal d = M Bidirectional Collapse audit across
      (2,2),(3,3),(4,4),(5,5) vs. explicit d = M + 1 continuous families, and
      floor-protected rigidity on the 256D SYM parity channel.
  S5: Exact 10x10 Stinespring U_dep (primitive completely depolarizing marginal
      vs. retained-comb exact zero), 4x4 non-Markovian backflow U_backflow, and
      symmetric forward & backward Markov-reset interpolation p_reset in [0,1].
  S6: Autonomous SYM Gauss-law comb quadriad (unified 3-point time averaging
      t in {1.1, 1.7, 2.3} across all four models):
      (1) 256D U(2), D=3 pure-fermion + exact Gauss (CAR, Cl_4^0, Dirac-sea real-
          symmetry protection, t-avg r^-6 -> r^-4, finite-bath time recurrence);
      (2) U(2), D=2 full dynamical W^2 != 0 + Yukawa + Gauss (Lambda_B=1..4);
      (3) U(2), D=3 full non-Abelian W^2,W^3 != 0 + exact V_c^tot quadratic
          subtraction + quartic [X^2,X^3]^2 + full Yukawa + exact Q_tot=0 Gauss
          (Lambda_B=1,2,3, dim 352, 832, 1600, negative controls, BOTH worst-case
          all-input eta_B and uniform-prior eta_B_bar);
      (4) 512D U(3), D=2 multi-color SYM (R_BH=0 vs. R_BH=1.0).

Usage:
  python scripts/verify_susy_matrix_rcpl.py
  python scripts/verify_susy_matrix_rcpl.py --no-figures
"""

from __future__ import annotations

import os

# Enforce strict single-threaded deterministic BLAS/LAPACK BEFORE importing numpy/scipy
for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_var] = "1"

import argparse
from fractions import Fraction
import hashlib
import json
import math
import pathlib
import sys
import time
from typing import Any

import numpy as np
from scipy import linalg, optimize, sparse
from scipy.sparse.linalg import expm_multiply

SEED = 20261130
ROOT_DIR = pathlib.Path(__file__).resolve().parents[1]
JSON_PATH = ROOT_DIR / "docs" / "numerical_verification.json"
FIG_DIR = ROOT_DIR / "paper" / "figures"


# =============================================================================
# Core Linear-Algebra & Quantum-Information Utilities
# =============================================================================

def herm(M: np.ndarray) -> np.ndarray:
    arr = np.asarray(M)
    if arr.size > 0:
        if np.iscomplexobj(arr):
            max_comp = max(float(np.max(np.abs(arr.real))), float(np.max(np.abs(arr.imag))))
        else:
            max_comp = float(np.max(np.abs(arr)))
        if math.isfinite(max_comp) and max_comp > 4.0e307:
            # Preserve exact-Hermitian inputs without halving small/subnormal entries (R12).
            if arr.ndim == 2 and arr.shape[0] == arr.shape[1]:
                if np.iscomplexobj(arr):
                    if (
                        np.array_equal(arr.real, arr.real.T)
                        and np.array_equal(arr.imag, -arr.imag.T)
                        and np.all(arr.diagonal().imag == 0.0)
                    ):
                        return arr.copy()
                else:
                    if np.array_equal(arr, arr.T):
                        return arr.copy()
            # Elementwise overflow-safe symmetrization (avoids eager overflow warnings and
            # preserves coexisting subnormal entries such as 2^-1074 alongside 2^1022).
            Ah = arr.conj().T
            if np.iscomplexobj(arr):
                big = (
                    (np.abs(arr.real) > 4.0e307)
                    | (np.abs(arr.imag) > 4.0e307)
                    | (np.abs(Ah.real) > 4.0e307)
                    | (np.abs(Ah.imag) > 4.0e307)
                )
            else:
                big = (np.abs(arr) > 4.0e307) | (np.abs(Ah) > 4.0e307)
            out = np.empty_like(arr, dtype=np.result_type(arr, 0.5))
            if np.any(big):
                out[big] = 0.5 * arr[big] + 0.5 * Ah[big]
            small = ~big
            if np.any(small):
                out[small] = 0.5 * (arr[small] + Ah[small])
            if out.ndim == 2 and out.shape[0] == out.shape[1]:
                np.fill_diagonal(out, arr.diagonal().real)
            return out
    return 0.5 * (arr + arr.conj().T)


def trace_norm(M: np.ndarray) -> float:
    return float(np.sum(linalg.svdvals(M)))


def psd_project(M: np.ndarray, tol: float = 1e-15) -> np.ndarray:
    H = herm(M)
    w, V = linalg.eigh(H)
    w = np.where(w > tol, w, 0.0)
    return (V * w) @ V.conj().T


def spectral_indicator(E: np.ndarray, tau: float) -> np.ndarray:
    w, V = linalg.eigh(herm(E))
    mask = w > tau
    if not np.any(mask):
        return np.zeros_like(E, dtype=np.complex128)
    Vm = V[:, mask]
    return herm(Vm @ Vm.conj().T)


_LOEWNER_TRACKER: dict[str, Any] | None = None


def _start_loewner_tracker() -> dict[str, Any]:
    global _LOEWNER_TRACKER
    _LOEWNER_TRACKER = {
        "n_calls": 0,
        "status_counts": {},
        "n_rank_truncated": 0,
        "n_unresolved_calls": 0,
        "n_empty_support": 0,
        "max_mixed_eps_num": 0.0,
        "max_cond_E": 0.0,
        "max_raw_cond_E": 0.0,
        "min_eig_ratio_all": float("inf"),
    }
    return _LOEWNER_TRACKER


def _stop_loewner_tracker() -> dict[str, Any]:
    global _LOEWNER_TRACKER
    out = _LOEWNER_TRACKER if _LOEWNER_TRACKER is not None else {}
    if out and not math.isfinite(out.get("min_eig_ratio_all", 0.0)):
        out["min_eig_ratio_all"] = 0.0
    _LOEWNER_TRACKER = None
    return out


def _record_loewner_call(cert: dict[str, Any]) -> dict[str, Any]:
    if _LOEWNER_TRACKER is not None:
        _LOEWNER_TRACKER["n_calls"] += 1
        st = cert["status"]
        _LOEWNER_TRACKER["status_counts"][st] = _LOEWNER_TRACKER["status_counts"].get(st, 0) + 1
        if cert.get("rank_truncated", False):
            _LOEWNER_TRACKER["n_rank_truncated"] += 1
        if cert.get("n_unresolved", 0) > 0:
            _LOEWNER_TRACKER["n_unresolved_calls"] += 1
        if cert.get("empty_support", False):
            _LOEWNER_TRACKER["n_empty_support"] += 1
        me = cert["mixed_eps_num"]
        if math.isfinite(me):
            _LOEWNER_TRACKER["max_mixed_eps_num"] = max(_LOEWNER_TRACKER["max_mixed_eps_num"], float(me))
        ce = cert["cond_E"]
        if math.isfinite(ce):
            _LOEWNER_TRACKER["max_cond_E"] = max(_LOEWNER_TRACKER["max_cond_E"], float(ce))
        rce = cert.get("raw_cond_E", ce)
        if math.isfinite(rce):
            _LOEWNER_TRACKER["max_raw_cond_E"] = max(_LOEWNER_TRACKER["max_raw_cond_E"], float(rce))
        lmax = cert.get("lambda_max_E", 0.0)
        lmin = cert.get("lambda_min_E", 0.0)
        if lmax > 0.0:
            _LOEWNER_TRACKER["min_eig_ratio_all"] = min(
                _LOEWNER_TRACKER["min_eig_ratio_all"], float(lmin / lmax)
            )
    return cert


def _is_exact_diagonal(M: np.ndarray) -> bool:
    """Entrywise off-diagonal zero test (immune to float64 squaring underflow at 2^-600)."""
    d = M.shape[0]
    if d <= 1:
        return True
    mask = ~np.eye(d, dtype=bool)
    return bool(not np.any(M[mask] != 0.0))


def _nan_propagating_max(vals: list[float]) -> float:
    """Label-order-invariant maximum: returns NaN whenever ANY branch value is NaN."""
    for v in vals:
        if math.isnan(v):
            return float("nan")
    return float(max(vals))


def certify_loewner_ratio(
    A: np.ndarray,
    E: np.ndarray,
    tol: float = 1e-12,
    leak_tol: float | None = None,
    exact_support_mask: np.ndarray | None = None,
    exp_A_shift: int = 0,
    exp_E_shift: int = 0,
) -> dict[str, Any]:
    """
    Scale-invariant numerical Loewner ratio estimator with residual diagnostics for
    A <= delta * E (with Hermitian PSD A, E).
    Distinguishes analytical exact-support mode from numerical eigendecomposition mode:
      - 'certified_infinite': exact-zero E with strictly positive A, OR caller-supplied
        exact kernel has leakage exceeding relative leak_tol. (Numerical mode with nonzero E
        never claims 'certified_infinite'; unresolved unbounded leakage returns
        'indeterminate_unbounded'.)
      - 'exact_support_finite': finite delta on a caller-supplied exact analytic support mask
        with well-conditioned E and zero positive kernel leakage (leak <= 0).
      - 'numerical_finite': finite numerical estimate where ALL eigenvalues of E exceed
        tol * scale_E (n_unresolved = 0) and cond(E) <= 1e8.
      - 'ill_conditioned': finite estimate on a well-resolved support (n_unresolved = 0,
        or exact support mask with zero positive kernel leakage) with cond(E) > 1e8.
      - 'indeterminate_rank': numerical mode encountered unresolved eigenvalues
        wE <= tol * scale_E (including tiny positive eigenvalues down to machine epsilon
        such as 2^{-52} or 2^{-50}); evaluates on all strictly positive eigenvalues without
        silently discarding tiny positive directions and reports raw_cond_E and n_unresolved.
      - 'indeterminate_unbounded': numerical mode detected leakage > leak_tol on unresolved
        directions (wE <= 0) without an analytical kernel certificate.
      - 'indeterminate_support_rank': exact-support mode could not resolve strict positivity
        inside the caller-supplied non-empty support block (min eigenvalue <= 1e-14 * scale_E,
        including float64 rounding to <= 0 on ill-conditioned positive-definite blocks);
        never mislabeled as 'certified_infinite'.
      - 'indeterminate_kernel': positive sub-threshold leakage (0 < leak <= leak_thresh)
        detected on a known/dropped kernel; never labeled finite-certified.
      - 'zero_E_zero_A': both E <= 0 and A <= 0 identically (ratio = 0).
    Every finite return path computes the actual Loewner residual max eig(A - delta * E).
    """
    if not (np.all(np.isfinite(A)) and np.all(np.isfinite(E))):
        return _record_loewner_call({
            "ratio": float("nan"),
            "status": "indeterminate_nonfinite",
            "lambda_min_E": float("nan"),
            "lambda_min_supp_E": float("nan"),
            "lambda_max_E": float("nan"),
            "cond_E": float("nan"),
            "raw_cond_E": float("nan"),
            "kernel_leak": float("nan"),
            "loewner_residual": float("nan"),
            "mixed_eps_num": float("nan"),
            "n_unresolved": 0,
            "rank_truncated": False,
            "empty_support": False,
        })

    H_A = herm(A)
    H_E = herm(E)
    max_abs_E = float(np.max(np.abs(H_E))) if H_E.size else 0.0
    max_abs_A = float(np.max(np.abs(H_A))) if H_A.size else 0.0
    exp_E_loc = 0 if (max_abs_E == 0.0 or (2.0 ** (-200) <= max_abs_E <= 2.0 ** 200)) else math.frexp(max_abs_E)[1]
    exp_A_loc = 0 if (max_abs_A == 0.0 or (2.0 ** (-200) <= max_abs_A <= 2.0 ** 200)) else math.frexp(max_abs_A)[1]
    H_E_p = H_E if exp_E_loc == 0 else _ldexp_array(H_E, -exp_E_loc)
    H_A_p = H_A if exp_A_loc == 0 else _ldexp_array(H_A, -exp_A_loc)
    exp_E = exp_E_loc + exp_E_shift
    exp_A = exp_A_loc + exp_A_shift

    wA_p = linalg.eigvalsh(H_A_p)
    scale_A_p = max(0.0, float(wA_p[-1]))
    scale_A = _ldexp_scalar(scale_A_p, exp_A)
    l_tol = tol if leak_tol is None else leak_tol

    def _leak_exceeds_thresh(leak_p_val: float, scale_E_p_val: float, leak_exp: int | None = None) -> bool:
        if leak_p_val <= 0.0:
            return False
        if scale_E_p_val <= 0.0 or l_tol <= 0.0:
            return True
        ml, el = math.frexp(leak_p_val)
        mt, et = math.frexp(l_tol)
        ms, es = math.frexp(scale_E_p_val)
        e_a_use = exp_A if leak_exp is None else leak_exp
        e_diff = (el + e_a_use) - (et + es + exp_E)
        if e_diff > 2:
            return True
        if e_diff < -2:
            return False
        return math.ldexp(ml, e_diff) > mt * ms

    def _safe_whitened_ratio(B_mat: np.ndarray, w_act_p: np.ndarray) -> tuple[float, bool]:
        if exp_A == 0 and exp_E == 0 and float(np.min(w_act_p)) >= 2.0 ** (-400):
            inv_sqrt = 1.0 / np.sqrt(w_act_p)
            M = (inv_sqrt[:, None] * B_mat) * inv_sqrt[None, :]
            if np.all(np.isfinite(M)):
                return max(0.0, float(np.max(linalg.eigvalsh(herm(M))))), False
        k_dim = len(w_act_p)
        mw_arr = [math.frexp(float(w_act_p[i])) for i in range(k_dim)]
        max_entry_exp: int | None = None
        for i in range(k_dim):
            ewi = mw_arr[i][1]
            for j in range(i, k_dim):
                bij = complex(B_mat[i, j])
                if bij == 0.0:
                    continue
                eb = max(
                    math.frexp(abs(bij.real))[1] if bij.real != 0.0 else -10**9,
                    math.frexp(abs(bij.imag))[1] if bij.imag != 0.0 else -10**9,
                )
                e_est = eb - ((ewi + mw_arr[j][1]) // 2)
                if max_entry_exp is None or e_est > max_entry_exp:
                    max_entry_exp = e_est
        if max_entry_exp is None:
            return 0.0, False
        M_s = np.zeros((k_dim, k_dim), dtype=np.complex128)
        for i in range(k_dim):
            mwi, ewi = mw_arr[i]
            for j in range(i, k_dim):
                bij = complex(B_mat[i, j])
                if bij == 0.0:
                    continue
                mwj, ewj = mw_arr[j]
                pw = mwi * mwj
                ew_ij = ewi + ewj
                if ew_ij & 1:
                    pw *= 2.0
                    ew_ij -= 1
                inv_s_ij = 1.0 / math.sqrt(pw)
                e_is_ij = -(ew_ij // 2)
                re_v = 0.0
                if bij.real != 0.0:
                    mr, er = math.frexp(bij.real)
                    re_v = _ldexp_scalar(mr * inv_s_ij, er + e_is_ij - max_entry_exp)
                im_v = 0.0
                if bij.imag != 0.0:
                    mi, ei = math.frexp(bij.imag)
                    im_v = _ldexp_scalar(mi * inv_s_ij, ei + e_is_ij - max_entry_exp)
                M_s[i, j] = complex(re_v, im_v)
                if i != j:
                    M_s[j, i] = complex(re_v, -im_v)
        val_s = max(0.0, float(np.max(linalg.eigvalsh(herm(M_s)))))
        val_out = _ldexp_scalar(val_s, max_entry_exp + exp_A - exp_E)
        return val_out, bool(val_s > 0.0 and val_out == 0.0)

    def _safe_residual(val: float) -> float:
        if not math.isfinite(val):
            return float("inf") if math.isinf(val) else float("nan")
        if exp_A == 0 and exp_E == 0 and val <= 2.0 ** 400:
            diff = herm(H_A_p - val * H_E_p)
            if np.all(np.isfinite(diff)):
                return float(np.max(linalg.eigvalsh(diff)))
        if val == 0.0:
            return _ldexp_scalar(float(np.max(linalg.eigvalsh(H_A_p))), exp_A)
        mv, ev = math.frexp(val)
        e_rel = ev + exp_E - exp_A
        if e_rel <= 200:
            val_rel = _ldexp_scalar(mv, e_rel)
            rp = float(np.max(linalg.eigvalsh(herm(H_A_p - val_rel * H_E_p))))
            return _ldexp_scalar(rp, exp_A)
        inv_val_rel = _ldexp_scalar(1.0 / mv, -e_rel)
        rs = float(np.max(linalg.eigvalsh(herm(inv_val_rel * H_A_p - H_E_p))))
        if rs == 0.0:
            return 0.0
        mrs, ers = math.frexp(rs)
        return _ldexp_scalar(mrs * mv, ers + ev + exp_E)

    if exact_support_mask is not None:
        mask = np.asarray(exact_support_mask, dtype=bool)
        supp_idx = np.where(mask)[0]
        ker_idx = np.where(~mask)[0]
        wE_all_p = linalg.eigvalsh(H_E_p)
        lam_min_raw_p = float(wE_all_p[0])
        lam_max_p = float(wE_all_p[-1])
        scale_E_p = max(0.0, lam_max_p)
        lam_max = _ldexp_scalar(lam_max_p, exp_E)
        lam_min_supp_p = (
            float(np.min(linalg.eigvalsh(herm(H_E_p[np.ix_(supp_idx, supp_idx)]))))
            if len(supp_idx)
            else 0.0
        )
        lam_min_supp = _ldexp_scalar(lam_min_supp_p, exp_E)
        cond_E = (lam_max_p / lam_min_supp_p) if lam_min_supp_p > 0.0 else float("inf")
        raw_cond_E = (lam_max_p / lam_min_raw_p) if lam_min_raw_p > 0.0 else float("inf")
        if len(ker_idx):
            # Extract known kernel block directly from unscaled H_A and pre-scale independently
            # so small positive kernel entries cannot underflow under global H_A scaling (R11).
            A_ker_raw = herm(H_A[np.ix_(ker_idx, ker_idx)])
            max_abs_ker = float(np.max(np.abs(A_ker_raw)))
            if max_abs_ker == 0.0:
                leak_ker_p = 0.0
                exp_ker = exp_A_shift
                leak = 0.0
            else:
                exp_ker_loc = (
                    0
                    if (2.0 ** (-200) <= max_abs_ker <= 2.0 ** 200)
                    else math.frexp(max_abs_ker)[1]
                )
                A_ker_s = A_ker_raw if exp_ker_loc == 0 else _ldexp_array(A_ker_raw, -exp_ker_loc)
                exp_ker = exp_ker_loc + exp_A_shift
                leak_ker_p = float(np.max(linalg.eigvalsh(A_ker_s)))
                leak = _ldexp_scalar(leak_ker_p, exp_ker)
        else:
            leak_ker_p = 0.0
            exp_ker = exp_A_shift
            leak = 0.0
        if not len(supp_idx) or scale_E_p <= 0.0:
            if scale_A_p <= 0.0 and leak_ker_p <= 0.0:
                return _record_loewner_call({
                    "ratio": 0.0,
                    "status": "zero_E_zero_A",
                    "lambda_min_E": 0.0,
                    "lambda_min_supp_E": 0.0,
                    "lambda_max_E": lam_max,
                    "cond_E": 1.0,
                    "raw_cond_E": 1.0,
                    "kernel_leak": max(0.0, leak),
                    "loewner_residual": 0.0,
                    "mixed_eps_num": 0.0,
                    "n_unresolved": 0,
                    "rank_truncated": False,
                    "empty_support": True,
                })
            return _record_loewner_call({
                "ratio": float("inf"),
                "status": "certified_infinite",
                "lambda_min_E": 0.0,
                "lambda_min_supp_E": 0.0,
                "lambda_max_E": lam_max,
                "cond_E": float("inf"),
                "raw_cond_E": float("inf"),
                "kernel_leak": max(scale_A, leak),
                "loewner_residual": float("inf"),
                "mixed_eps_num": float("inf"),
                "n_unresolved": 0,
                "rank_truncated": False,
                "empty_support": True,
            })

        if len(ker_idx) and _leak_exceeds_thresh(leak_ker_p, scale_E_p, leak_exp=exp_ker):
            return _record_loewner_call({
                "ratio": float("inf"),
                "status": "certified_infinite",
                "lambda_min_E": 0.0,
                "lambda_min_supp_E": lam_min_supp,
                "lambda_max_E": lam_max,
                "cond_E": cond_E,
                "raw_cond_E": raw_cond_E,
                "kernel_leak": leak,
                "loewner_residual": float("inf"),
                "mixed_eps_num": float("inf"),
                "n_unresolved": 0,
                "rank_truncated": False,
                "empty_support": False,
            })
        Es_blk_p = herm(H_E_p[np.ix_(supp_idx, supp_idx)])
        As_blk_p = herm(H_A_p[np.ix_(supp_idx, supp_idx)])
        w_s_p, V_s = linalg.eigh(Es_blk_p)
        w_s0 = _ldexp_scalar(float(w_s_p[0]), exp_E)
        if float(w_s_p[0]) <= 1e-14 * scale_E_p:
            # Support block positivity cannot be resolved in float64 (e.g., det = 2^{-56}
            # rounding to <= 0 or machine noise). Never mislabel as certified_infinite!
            if scale_A_p <= 0.0 and leak_ker_p <= 0.0 and float(w_s_p[0]) <= 0.0:
                return _record_loewner_call({
                    "ratio": 0.0,
                    "status": "zero_E_zero_A" if scale_E_p <= 0.0 else "zero_A",
                    "lambda_min_E": w_s0,
                    "lambda_min_supp_E": w_s0,
                    "lambda_max_E": lam_max,
                    "cond_E": float("inf"),
                    "raw_cond_E": raw_cond_E,
                    "kernel_leak": max(0.0, leak),
                    "loewner_residual": 0.0,
                    "mixed_eps_num": 0.0,
                    "n_unresolved": int(np.sum(w_s_p <= 1e-14 * scale_E_p)),
                    "rank_truncated": False,
                    "empty_support": False,
                })
            return _record_loewner_call({
                "ratio": float("nan"),
                "status": "indeterminate_support_rank",
                "lambda_min_E": 0.0 if len(ker_idx) else w_s0,
                "lambda_min_supp_E": w_s0,
                "lambda_max_E": lam_max,
                "cond_E": float("inf") if float(w_s_p[0]) <= 0.0 else float(lam_max_p / float(w_s_p[0])),
                "raw_cond_E": raw_cond_E,
                "kernel_leak": max(0.0, leak),
                "loewner_residual": float("nan"),
                "mixed_eps_num": float("nan"),
                "n_unresolved": int(np.sum(w_s_p <= 1e-14 * scale_E_p)),
                "rank_truncated": False,
                "empty_support": False,
            })
        val, val_uf = _safe_whitened_ratio(V_s.conj().T @ As_blk_p @ V_s, w_s_p)
        resid = _safe_residual(val)
        if len(ker_idx) and leak > 0.0 and math.isfinite(resid):
            resid = max(resid, leak)
        # Any strictly positive leakage (even 2^-54 or s*2^-1074) on a known exact kernel cannot be
        # certified finite; flag as 'indeterminate_kernel'.
        if len(ker_idx) and leak_ker_p > 0.0:
            status = "indeterminate_kernel"
        elif val_uf:
            status = "indeterminate_underflow"
        elif math.isinf(val):
            status = "overflow_infinite"
        elif cond_E > 1e8:
            status = "ill_conditioned"
        else:
            status = "exact_support_finite"
        return _record_loewner_call({
            "ratio": val,
            "status": status,
            "lambda_min_E": 0.0 if len(ker_idx) else lam_min_supp,
            "lambda_min_supp_E": lam_min_supp,
            "lambda_max_E": lam_max,
            "cond_E": cond_E,
            "raw_cond_E": raw_cond_E,
            "kernel_leak": max(0.0, leak),
            "loewner_residual": resid,
            "mixed_eps_num": max(0.0, resid),
            "n_unresolved": 0,
            "rank_truncated": False,
            "empty_support": False,
        })

    # Numerical eigendecomposition mode (scale-invariant relative tolerances;
    # never treats tiny positive eigenvalues wE > 0 as exact analytical kernel!)
    wE_p, VE = linalg.eigh(H_E_p)
    lam_min_all_p = float(wE_p[0])
    lam_max_p = float(wE_p[-1])
    scale_E_p = max(0.0, lam_max_p)
    lam_min_all = _ldexp_scalar(lam_min_all_p, exp_E)
    lam_max = _ldexp_scalar(lam_max_p, exp_E)
    raw_cond_E = (lam_max_p / lam_min_all_p) if lam_min_all_p > 0.0 else float("inf")
    if scale_E_p <= 0.0:
        if scale_A_p <= 0.0:
            return _record_loewner_call({
                "ratio": 0.0,
                "status": "zero_E_zero_A",
                "lambda_min_E": lam_min_all,
                "lambda_min_supp_E": 0.0,
                "lambda_max_E": lam_max,
                "cond_E": 1.0,
                "raw_cond_E": 1.0,
                "kernel_leak": 0.0,
                "loewner_residual": 0.0,
                "mixed_eps_num": 0.0,
                "n_unresolved": int(len(wE_p)),
                "rank_truncated": False,
                "empty_support": True,
            })
        return _record_loewner_call({
            "ratio": float("inf"),
            "status": "certified_infinite",
            "lambda_min_E": lam_min_all,
            "lambda_min_supp_E": 0.0,
            "lambda_max_E": lam_max,
            "cond_E": float("inf"),
            "raw_cond_E": float("inf"),
            "kernel_leak": scale_A,
            "loewner_residual": float("inf"),
            "mixed_eps_num": float("inf"),
            "n_unresolved": int(len(wE_p)),
            "rank_truncated": False,
            "empty_support": True,
        })

    rel_tol_p = tol * scale_E_p

    unresolved = wE_p <= rel_tol_p
    strict_pos = wE_p > 0.0
    exact_nonpos = wE_p <= 0.0
    n_unresolved = int(np.sum(unresolved))

    # Fast, clean path: every eigenvalue of E is cleanly above tol * scale_E
    if n_unresolved == 0:
        lam_min_supp_p = float(wE_p[0])
        lam_min_supp = _ldexp_scalar(lam_min_supp_p, exp_E)
        cond_E = lam_max_p / lam_min_supp_p
        val, val_uf = _safe_whitened_ratio(VE.conj().T @ H_A_p @ VE, wE_p)
        resid = _safe_residual(val)
        if val_uf:
            status = "indeterminate_underflow"
        elif math.isinf(val):
            status = "overflow_infinite"
        elif cond_E > 1e8:
            status = "ill_conditioned"
        else:
            status = "numerical_finite"
        return _record_loewner_call({
            "ratio": val,
            "status": status,
            "lambda_min_E": lam_min_all,
            "lambda_min_supp_E": lam_min_supp,
            "lambda_max_E": lam_max,
            "cond_E": cond_E,
            "raw_cond_E": raw_cond_E,
            "kernel_leak": 0.0,
            "loewner_residual": resid,
            "mixed_eps_num": max(0.0, resid),
            "n_unresolved": 0,
            "rank_truncated": False,
            "empty_support": False,
        })

    # Unresolved eigenvalues exist (wE <= tol * scale_E).
    # Measure leakage on numerically non-positive directions (if any) separately from tiny_pos.
    leak_nonpos_p = 0.0
    if np.any(exact_nonpos):
        Vz = VE[:, exact_nonpos]
        leak_nonpos_p = float(np.max(linalg.eigvalsh(herm(Vz.conj().T @ H_A_p @ Vz))))
        if _leak_exceeds_thresh(leak_nonpos_p, scale_E_p):
            # In numerical mode without an analytical kernel mask, flag as 'indeterminate_unbounded'
            # rather than 'certified_infinite'.
            return _record_loewner_call({
                "ratio": float("inf"),
                "status": "indeterminate_unbounded",
                "lambda_min_E": lam_min_all,
                "lambda_min_supp_E": _ldexp_scalar(float(np.min(wE_p[strict_pos])), exp_E) if np.any(strict_pos) else 0.0,
                "lambda_max_E": lam_max,
                "cond_E": float("inf"),
                "raw_cond_E": raw_cond_E,
                "kernel_leak": _ldexp_scalar(leak_nonpos_p, exp_A),
                "loewner_residual": float("inf"),
                "mixed_eps_num": float("inf"),
                "n_unresolved": n_unresolved,
                "rank_truncated": True,
                "empty_support": not bool(np.any(strict_pos)),
            })

    # Never discard strictly positive tiny eigenvalues (e.g. 2^-52, 2^-50): evaluate on ALL
    # strictly positive eigenvalues wE > 0 and flag 'indeterminate_rank' (or 'indeterminate_kernel'
    # if positive leakage existed on dropped non-positive directions).
    leak_nonpos = _ldexp_scalar(leak_nonpos_p, exp_A)
    if not np.any(strict_pos):
        resid_p = float(np.max(linalg.eigvalsh(H_A_p)))
        resid = _ldexp_scalar(resid_p, exp_A)
        status = "indeterminate_kernel" if resid_p > 0.0 else "zero_E_zero_A"
        return _record_loewner_call({
            "ratio": 0.0,
            "status": status,
            "lambda_min_E": lam_min_all,
            "lambda_min_supp_E": 0.0,
            "lambda_max_E": lam_max,
            "cond_E": float("inf"),
            "raw_cond_E": raw_cond_E,
            "kernel_leak": max(leak_nonpos, resid),
            "loewner_residual": resid,
            "mixed_eps_num": max(0.0, resid),
            "n_unresolved": n_unresolved,
            "rank_truncated": True,
            "empty_support": True,
        })

    Vs = VE[:, strict_pos]
    w_act_p = wE_p[strict_pos]
    lam_min_supp_p = float(np.min(w_act_p))
    lam_min_supp = _ldexp_scalar(lam_min_supp_p, exp_E)
    cond_E = lam_max_p / lam_min_supp_p if lam_min_supp_p > 0.0 else float("inf")
    val, val_uf = _safe_whitened_ratio(Vs.conj().T @ H_A_p @ Vs, w_act_p)
    resid = _safe_residual(val)
    dropped_any = bool(np.any(exact_nonpos))

    if dropped_any and leak_nonpos_p > 0.0:
        status = "indeterminate_kernel"
    elif val_uf:
        status = "indeterminate_underflow"
    else:
        status = "indeterminate_rank"

    return _record_loewner_call({
        "ratio": val,
        "status": status,
        "lambda_min_E": lam_min_all,
        "lambda_min_supp_E": lam_min_supp,
        "lambda_max_E": lam_max,
        "cond_E": cond_E,
        "raw_cond_E": raw_cond_E,
        "kernel_leak": max(0.0, leak_nonpos),
        "loewner_residual": resid,
        "mixed_eps_num": max(0.0, resid),
        "n_unresolved": n_unresolved,
        "rank_truncated": dropped_any,
        "empty_support": False,
    })


def _ldexp_array(arr: np.ndarray, exp_shift: int) -> np.ndarray:
    """Exact power-of-2 exponent shift safe across arbitrary exponents including subnormals (2^-1074)."""
    if exp_shift == 0:
        return arr.copy()
    out = arr.copy()
    rem = exp_shift
    while rem > 1000:
        out = out * math.ldexp(1.0, 1000)
        rem -= 1000
    while rem < -1000:
        out = out * math.ldexp(1.0, -1000)
        rem += 1000
    if rem != 0:
        out = out * math.ldexp(1.0, rem)
    return out


def _ldexp_scalar(val: float, exp_shift: int) -> float:
    """Exact power-of-2 scalar shift safe across subnormal exponents (|exp_shift| > 1022)."""
    if val == 0.0 or not math.isfinite(val) or exp_shift == 0:
        return float(val)
    try:
        return math.ldexp(val, exp_shift)
    except OverflowError:
        return float("inf") if val > 0.0 else float("-inf")


def _fraction_to_float64_interval(q: Fraction) -> tuple[float, float]:
    """Return the tightest IEEE-754 binary64 interval [lo, hi] strictly enclosing non-negative Fraction q."""
    if q <= 0:
        return 0.0, 0.0
    num, den = q.numerator, q.denominator
    shift = num.bit_length() - den.bit_length()
    if shift >= 0:
        if num < (den << shift):
            shift -= 1
    else:
        if (num << (-shift)) < den:
            shift -= 1
    if shift > 1023:
        return float(np.finfo(np.float64).max), float("inf")
    if shift < -1074:
        return 0.0, math.ldexp(1.0, -1074)
    try:
        f = float(q)
    except OverflowError:
        return float(np.finfo(np.float64).max), float("inf")
    if not math.isfinite(f):
        return float(np.finfo(np.float64).max), float("inf")
    fq = Fraction(f)
    if fq == q:
        return f, f
    if fq < q:
        return f, math.nextafter(f, math.inf)
    return max(0.0, math.nextafter(f, -math.inf)), f


def _fraction_ldexp_to_float64_interval(q: Fraction, exp_shift: int) -> tuple[float, float]:
    """Return the tightest IEEE-754 binary64 interval [lo, hi] strictly enclosing non-negative q * 2^exp_shift."""
    if q <= 0:
        return 0.0, 0.0
    num, den = q.numerator, q.denominator
    shift = num.bit_length() - den.bit_length()
    if shift >= 0:
        if num < (den << shift):
            shift -= 1
    else:
        if (num << (-shift)) < den:
            shift -= 1
    total_shift = shift + exp_shift
    if total_shift > 1023:
        return float(np.finfo(np.float64).max), float("inf")
    if total_shift < -1074:
        return 0.0, math.ldexp(1.0, -1074)
    if exp_shift > 0:
        q_shifted = Fraction(num << exp_shift, den)
    elif exp_shift < 0:
        q_shifted = Fraction(num, den << (-exp_shift))
    else:
        q_shifted = q
    return _fraction_to_float64_interval(q_shifted)


def certify_floor_regularized_loewner_ratio(
    A: np.ndarray,
    E: np.ndarray,
    p_min: float,
) -> dict[str, Any]:
    """
    Doubly scale-invariant primal-dual floor-regularized relative defect via the Hermitian S-lemma:
      delta_reg(p_min) = sup_{||v||=1, <v|E|v> >= p_min} <v|A|v> / <v|E|v>
                       = inf { delta >= 0 : exists nu >= 0, A - delta E + nu (E - p_min I) <= 0 }.
    Normalizes both E -> E/s_E and A -> A/s_A using two-stage exact power-of-2 exponent shifts
    (safe down to binary64 subnormals 2^-1074); solves exact-diagonal interior/unconstrained pairs
    in exact arbitrary-precision Fraction Charnes-Cooper vertex/edge arithmetic with outward IEEE-754
    enclosure; gates zero_A on strict non-diagonal feasibility; forms D_E = H_E - p_min I directly
    in shifted coordinates (Sterbenz-exact near the boundary) and pairs every non-diagonal interior
    solution with a one-sided Weyl-certified dual upper bound and one-sided rounding-safe feasible
    primal pure state.
    """
    if not (np.all(np.isfinite(A)) and np.all(np.isfinite(E)) and math.isfinite(float(p_min))):
        return {
            "ratio": float("nan"),
            "dual_ub": float("nan"),
            "primal_lb": float("nan"),
            "primal_witness_E": float("nan"),
            "rel_gap": float("nan"),
            "abs_gap": float("nan"),
            "status": "indeterminate_nonfinite",
        }
    if float(p_min) < 0.0:
        return {
            "ratio": float("nan"),
            "dual_ub": float("nan"),
            "primal_lb": float("nan"),
            "primal_witness_E": float("nan"),
            "rel_gap": float("nan"),
            "abs_gap": float("nan"),
            "status": "infeasible",
        }
    H_A = herm(A)
    H_E = herm(E)
    d = H_E.shape[0]
    I_d = np.eye(d, dtype=np.complex128)
    eps_mach = float(np.finfo(np.float64).eps)
    is_diag_E = _is_exact_diagonal(H_E)
    is_diag_A = _is_exact_diagonal(H_A)
    is_both_diag = is_diag_E and is_diag_A
    max_abs_E = float(np.max(np.abs(H_E)))
    max_abs_A = float(np.max(np.abs(H_A)))
    if max_abs_E <= 0.0:
        return {
            "ratio": float("nan"),
            "dual_ub": float("nan"),
            "primal_lb": float("nan"),
            "primal_witness_E": float("nan"),
            "rel_gap": float("nan"),
            "abs_gap": float("nan"),
            "status": "infeasible",
        }
    # Two-stage exact power-of-2 exponent shift eliminates LAPACK underflow/overflow down to 2^-1074 with ZERO mantissa roundoff
    _, exp_E = math.frexp(max_abs_E)
    H_E_p = _ldexp_array(H_E, -exp_E)
    p_min_p = _ldexp_scalar(float(p_min), -exp_E)
    if is_diag_E:
        diag_e = np.diag(H_E_p).real.astype(np.float64)
        order = np.argsort(diag_e)
        wE_p = diag_e[order]
        VE = np.eye(d, dtype=np.complex128)[:, order]
    else:
        wE_p, VE = linalg.eigh(H_E_p)
    s_E_p = float(wE_p[-1])
    s_E = _ldexp_scalar(s_E_p, exp_E)
    if max_abs_A <= 0.0:
        exp_A, H_A_p, s_A_p, s_A = 0, H_A, 0.0, 0.0
    else:
        _, exp_A = math.frexp(max_abs_A)
        H_A_p = _ldexp_array(H_A, -exp_A)
        if is_diag_A:
            s_A_p = max(0.0, float(np.max(np.diag(H_A_p).real)))
        else:
            wA_p = linalg.eigvalsh(H_A_p)
            s_A_p = max(0.0, float(wA_p[-1]))
        s_A = _ldexp_scalar(s_A_p, exp_A)

    if s_E_p <= 0.0 or (is_diag_E and p_min_p > s_E_p) or (p_min_p > s_E_p * (1.0 + 1e-14)):
        return {
            "ratio": float("nan"),
            "dual_ub": float("nan"),
            "primal_lb": float("nan"),
            "primal_witness_E": float("nan"),
            "rel_gap": float("nan"),
            "abs_gap": float("nan"),
            "status": "infeasible",
        }
    if not is_diag_E and p_min_p > s_E_p:
        return {
            "ratio": float("nan"),
            "dual_ub": float("nan"),
            "primal_lb": float("nan"),
            "primal_witness_E": float("nan"),
            "rel_gap": float("nan"),
            "abs_gap": float("nan"),
            "status": "indeterminate_boundary",
        }
    if s_A_p <= 0.0:
        if is_diag_E:
            e_f_z = [Fraction(float(H_E[i, i].real)) for i in range(d)]
            p_f_z = Fraction(float(p_min))
            if max(e_f_z) < p_f_z or max(e_f_z) <= 0:
                return {
                    "ratio": float("nan"),
                    "dual_ub": float("nan"),
                    "primal_lb": float("nan"),
                    "primal_witness_E": float("nan"),
                    "rel_gap": float("nan"),
                    "abs_gap": float("nan"),
                    "status": "infeasible",
                }
        else:
            D_E_z = herm(H_E_p - p_min_p * I_d)
            s_D_z = float(np.linalg.norm(D_E_z, ord="fro"))
            max_D_z = float(np.max(linalg.eigvalsh(D_E_z)))
            if max_D_z < 32.0 * d * eps_mach * s_D_z:
                return {
                    "ratio": float("nan"),
                    "dual_ub": float("nan"),
                    "primal_lb": float("nan"),
                    "primal_witness_E": float("nan"),
                    "rel_gap": float("nan"),
                    "abs_gap": float("nan"),
                    "status": "indeterminate_boundary",
                }
        return {
            "ratio": 0.0,
            "dual_ub": 0.0,
            "primal_lb": 0.0,
            "primal_witness_E": s_E,
            "rel_gap": 0.0,
            "abs_gap": 0.0,
            "status": "zero_A",
        }

    Et = H_E_p / s_E_p
    At = H_A_p / s_A_p
    pt = p_min_p / s_E_p
    s_A_ub_p = s_A_p * (1.0 + (0.0 if is_diag_A else 64.0 * d * eps_mach))
    inv_pt_safe = (
        ((1.0 + (4.0 * eps_mach if is_diag_A else 64.0 * d * eps_mach)) / pt)
        if pt > 0.0
        else float("inf")
    )
    universal_cap = (
        _fraction_ldexp_to_float64_interval(Fraction(s_A_ub_p) / Fraction(float(p_min)), exp_A)[1]
        if float(p_min) > 0.0
        else float("inf")
    )
    q_scale = Fraction(s_A_p) / Fraction(s_E_p)
    exp_diff = exp_A - exp_E
    wEt = wE_p / s_E_p

    def _scale_back_down(val_t: float) -> float:
        if not math.isfinite(val_t):
            return float(val_t)
        if val_t <= 0.0:
            return 0.0
        return _fraction_ldexp_to_float64_interval(Fraction(val_t) * q_scale, exp_diff)[0]

    def _scale_back_up(val_t: float) -> float:
        if not math.isfinite(val_t):
            return float(val_t)
        if val_t <= 0.0:
            return 0.0
        return _fraction_ldexp_to_float64_interval(Fraction(val_t) * q_scale, exp_diff)[1]

    def _final_rel_gap(lb_val: float, ub_val: float, rg_t: float) -> float:
        if not (math.isfinite(lb_val) and math.isfinite(ub_val)):
            return float("inf")
        if abs(ub_val) > 0.0:
            rg_f = float(abs(ub_val - lb_val) / abs(ub_val))
        else:
            rg_f = 0.0 if lb_val == 0.0 else float("inf")
        return max(rg_t, rg_f)

    def eval_feasible_primal_witnesses(
        feas_margin_p: float = 0.0,
        conservative_ratio: bool = False,
    ) -> tuple[float, float]:
        """Search explicit pure states verified feasible on original (H_E, p_min).
        Returns outward-downward (primal_lb_out, wit_e_out) directly in output units."""
        best_lb_out = -1.0
        best_e_out = float("nan")
        err_e_p = (32.0 * d * eps_mach * s_E_p) if (conservative_ratio and not is_diag_E) else 0.0
        err_a_p = (32.0 * d * eps_mach * s_A_p) if (conservative_ratio or not is_diag_A) else 0.0
        p_min_q = Fraction(float(p_min))

        def try_vec(v: np.ndarray) -> None:
            nonlocal best_lb_out, best_e_out
            nrm = float(np.linalg.norm(v))
            if nrm <= 0.0:
                return
            vn = v / nrm
            is_coord = bool(np.count_nonzero(vn) == 1)
            if is_diag_E:
                nz_k = [k for k in range(d) if vn[k] != 0]
                if not nz_k:
                    return
                w_q = [Fraction(float(vn[k].real)) ** 2 + Fraction(float(vn[k].imag)) ** 2 for k in nz_k]
                norm2_q = sum(w_q, Fraction(0))
                if norm2_q <= 0:
                    return
                e_num_q = sum((w_q[t] * Fraction(float(H_E[nz_k[t], nz_k[t]].real)) for t in range(len(nz_k))), Fraction(0))
                if e_num_q < p_min_q * norm2_q or e_num_q <= 0:
                    return
                if is_both_diag:
                    a_num_q = sum((w_q[t] * max(Fraction(0), Fraction(float(H_A[nz_k[t], nz_k[t]].real))) for t in range(len(nz_k))), Fraction(0))
                    lb_out = _fraction_to_float64_interval(a_num_q / e_num_q)[0]
                else:
                    e_orig_q = e_num_q / norm2_q
                    num_p = max(0.0, float((vn.conj() @ H_A_p @ vn).real))
                    num_lb_p = max(0.0, num_p - err_a_p)
                    lb_out = (
                        _fraction_ldexp_to_float64_interval(Fraction(num_lb_p) / e_orig_q, exp_A)[0]
                        if num_lb_p > 0.0
                        else 0.0
                    )
                if lb_out > best_lb_out:
                    best_lb_out = lb_out
                    best_e_out = float(e_num_q / norm2_q)
                return
            err_e_loc = err_e_p if (not is_diag_E or is_coord) else (8.0 * d * eps_mach * s_E_p)
            den_p = float((vn.conj() @ H_E_p @ vn).real)
            if den_p >= p_min_p + max(feas_margin_p, err_e_loc) and den_p > 0.0:
                num_p = max(0.0, float((vn.conj() @ H_A_p @ vn).real))
                num_lb_p = max(0.0, num_p - err_a_p)
                den_ub_p = den_p + err_e_loc
                lb_out = (
                    _fraction_ldexp_to_float64_interval(Fraction(num_lb_p) / Fraction(den_ub_p), exp_diff)[0]
                    if num_lb_p > 0.0
                    else 0.0
                )
                if lb_out > best_lb_out:
                    best_lb_out = lb_out
                    best_e_out = _ldexp_scalar(den_p, exp_E)

        for i in range(d):
            if float(wE_p[i]) >= p_min_p + feas_margin_p:
                try_vec(VE[:, i])
        # Exact 2-eigenvector mixtures straddling p_min_p
        A_eig_p = herm(VE.conj().T @ H_A_p @ VE)
        for i in range(d):
            if float(wE_p[i]) <= p_min_p + feas_margin_p:
                continue
            for j in range(d):
                if float(wE_p[j]) >= p_min_p + feas_margin_p:
                    continue
                de = float(wE_p[i]) - float(wE_p[j])
                w = (p_min_p + feas_margin_p - float(wE_p[j])) / de
                a_ij = complex(A_eig_p[i, j])
                ph = np.exp(-1j * math.atan2(a_ij.imag, a_ij.real)) if abs(a_ij) > 0.0 else 1.0
                w_cands = [w, w * (1.0 + 1e-14), w * (1.0 + 1e-12), w + 1e-15, w + 1e-14]
                if de > 0.0:
                    for eps_e in (1e-15, 1e-14, 1e-13):
                        w_cands.append(w + (eps_e * s_E_p) / de)
                for w_raw in w_cands:
                    wf = min(1.0, max(0.0, w_raw))
                    v_mix = math.sqrt(wf) * VE[:, i] + math.sqrt(1.0 - wf) * ph * VE[:, j]
                    try_vec(v_mix)
        return (best_lb_out, best_e_out) if best_lb_out >= 0.0 else (float("nan"), float("nan"))

    # Boundary & near-boundary regime (pt >= 1 - 1e-12):
    # Only exact diagonal-E inputs with exact p_min == max_i E_ii and an isolated maximal
    # eigenspace can be certified as boundary_max_eigenspace (with exact Fraction outward
    # enclosure on both-diagonal or 1D maximal eigenspaces, and one-sided eigh margins +
    # outward scaling on multi-D non-diagonal-A maximal eigenspaces). All non-diagonal-E
    # near-boundary inputs route to indeterminate_boundary with outward rounding safety.
    if pt >= 1.0 - 1e-12:
        exact_top_mask = wE_p >= s_E_p
        near_top_mask = wEt >= 1.0 - 1e-10
        isolated_exact = (
            is_diag_E
            and (p_min_p == s_E_p)
            and bool(np.array_equal(exact_top_mask, near_top_mask))
        )
        if isolated_exact:
            e_fb = [Fraction(float(H_E[i, i].real)) for i in range(d)]
            p_fb = Fraction(float(p_min))
            exact_top_indices = [i for i in range(d) if e_fb[i] == p_fb and e_fb[i] > 0]
            if exact_top_indices and max(e_fb) == p_fb:
                if is_both_diag or len(exact_top_indices) == 1:
                    a_fb = [max(Fraction(0), Fraction(float(H_A[i, i].real))) for i in range(d)]
                    opt_qb = max(a_fb[i] / e_fb[i] for i in exact_top_indices)
                    lb_b, ub_b = _fraction_to_float64_interval(opt_qb)
                    rg_b = (
                        float(abs(ub_b - lb_b) / abs(ub_b))
                        if (math.isfinite(ub_b) and abs(ub_b) > 0.0)
                        else (0.0 if (lb_b == 0.0 and ub_b == 0.0) else float("inf"))
                    )
                    st_b = (
                        "boundary_max_eigenspace"
                        if (math.isfinite(lb_b) and math.isfinite(ub_b) and lb_b <= ub_b and rg_b <= 1e-6)
                        else "indeterminate_boundary"
                    )
                    return {
                        "ratio": ub_b,
                        "dual_ub": ub_b,
                        "primal_lb": lb_b,
                        "primal_witness_E": float(p_fb),
                        "rel_gap": rg_b,
                        "abs_gap": float(abs(ub_b - lb_b)) if (math.isfinite(ub_b) and math.isfinite(lb_b)) else float("inf"),
                        "status": st_b,
                    }
                # Multi-dimensional isolated coordinate maximal eigenspace with non-diagonal A_top:
                # apply one-sided eigh error margins and exact outward binary64 scaling.
                k_top = len(exact_top_indices)
                A_top_p = herm(H_A_p[np.ix_(exact_top_indices, exact_top_indices)])
                wAt, VAt = linalg.eigh(A_top_p)
                v_sub = VAt[:, -1]
                v_sub = v_sub / float(np.linalg.norm(v_sub))
                err_top_p = 32.0 * k_top * eps_mach * s_A_p
                num_lb_p = max(0.0, float((v_sub.conj() @ A_top_p @ v_sub).real) - err_top_p)
                num_ub_p = max(0.0, float(wAt[-1])) + err_top_p
                lb_b = _fraction_ldexp_to_float64_interval(Fraction(num_lb_p) / Fraction(s_E_p), exp_diff)[0]
                ub_b = _fraction_ldexp_to_float64_interval(Fraction(num_ub_p) / Fraction(s_E_p), exp_diff)[1]
                rg_t_b = (
                    float(abs(num_ub_p - num_lb_p) / abs(num_ub_p))
                    if num_ub_p > 0.0
                    else (0.0 if num_lb_p == 0.0 else float("inf"))
                )
                rg_b = _final_rel_gap(lb_b, ub_b, rg_t_b)
                if math.isfinite(lb_b) and math.isfinite(ub_b) and lb_b > ub_b:
                    st_b = "bound_inversion_warning"
                elif math.isfinite(lb_b) and math.isfinite(ub_b) and math.isfinite(rg_b) and rg_b <= 1e-6:
                    st_b = "boundary_max_eigenspace"
                else:
                    st_b = "indeterminate_boundary"
                return {
                    "ratio": ub_b,
                    "dual_ub": ub_b,
                    "primal_lb": lb_b,
                    "primal_witness_E": float(p_fb),
                    "rel_gap": rg_b,
                    "abs_gap": float(abs(ub_b - lb_b)) if (math.isfinite(ub_b) and math.isfinite(lb_b)) else float("inf"),
                    "status": st_b,
                }
        # Near-degenerate cluster or unresolved boundary interior:
        # Universal upper bound s_A / p_min (outward-safe with eigh rounding margin on non-diagonal A/E)
        # and one-sided rounding-safe primal lower bound (falling back to trivial PSD lower bound 0.0).
        dual_ub_t_b = ((1.0 + (4.0 * eps_mach if is_both_diag else 64.0 * d * eps_mach)) / pt) if pt > 0.0 else float("inf")
        dual_ub_b = min(universal_cap, _scale_back_up(dual_ub_t_b)) if math.isfinite(dual_ub_t_b) else universal_cap
        feas_margin_b = 0.0 if is_diag_E else 64.0 * d * eps_mach * s_E_p
        primal_lb_b, wit_e_b = eval_feasible_primal_witnesses(
            feas_margin_p=feas_margin_b, conservative_ratio=not is_diag_E
        )
        if not math.isfinite(primal_lb_b):
            primal_lb_b = 0.0
            wit_e_b = float("nan")
        rel_gap_b = _final_rel_gap(primal_lb_b, dual_ub_b, 0.0)
        abs_gap_b = float(abs(dual_ub_b - primal_lb_b)) if (math.isfinite(dual_ub_b) and math.isfinite(primal_lb_b)) else float("inf")
        if (not math.isnan(primal_lb_b)) and (not math.isnan(dual_ub_b)) and primal_lb_b > dual_ub_b:
            return {
                "ratio": dual_ub_b,
                "dual_ub": dual_ub_b,
                "primal_lb": primal_lb_b,
                "primal_witness_E": wit_e_b,
                "rel_gap": rel_gap_b,
                "abs_gap": abs_gap_b,
                "status": "bound_inversion_warning",
            }
        return {
            "ratio": dual_ub_b,
            "dual_ub": dual_ub_b,
            "primal_lb": primal_lb_b,
            "primal_witness_E": wit_e_b,
            "rel_gap": rel_gap_b,
            "abs_gap": abs_gap_b,
            "status": "indeterminate_boundary",
        }

    # Exact-diagonal solver (both constrained interior and unconstrained diagonal pairs, pt < 1 - 1e-12):
    # Exact arbitrary-precision Fraction Charnes-Cooper vertex/edge enumeration on binary64 inputs
    # with tightest outward IEEE-754 enclosure (zero product underflow, zero 1-ULP escape, zero pt==0 crash).
    if is_both_diag:
        e_f = [Fraction(float(H_E[i, i].real)) for i in range(d)]
        a_f = [max(Fraction(0), Fraction(float(H_A[i, i].real))) for i in range(d)]
        p_f = Fraction(float(p_min))
        if max(e_f) < p_f or max(e_f) <= 0:
            return {
                "ratio": float("nan"),
                "dual_ub": float("nan"),
                "primal_lb": float("nan"),
                "primal_witness_E": float("nan"),
                "rel_gap": float("nan"),
                "abs_gap": float("nan"),
                "status": "infeasible",
            }
        if p_f <= 0 and any(e_f[i] == 0 and a_f[i] > 0 for i in range(d)):
            return {
                "ratio": float("inf"),
                "dual_ub": float("inf"),
                "primal_lb": float("inf"),
                "primal_witness_E": 0.0,
                "rel_gap": float("nan"),
                "abs_gap": float("nan"),
                "status": "indeterminate_unbounded",
            }
        best_opt_q: Fraction | None = None
        best_e_f: Fraction | None = None
        for i in range(d):
            if e_f[i] >= p_f and e_f[i] > 0:
                r_i = a_f[i] / e_f[i]
                if best_opt_q is None or r_i > best_opt_q:
                    best_opt_q = r_i
                    best_e_f = e_f[i]
        if p_f > 0:
            for i in range(d):
                if e_f[i] <= p_f:
                    continue
                dp_f = e_f[i] - p_f
                for j in range(d):
                    if e_f[j] >= p_f:
                        continue
                    dm_f = p_f - e_f[j]
                    r_ij = (dm_f * a_f[i] + dp_f * a_f[j]) / ((dp_f + dm_f) * p_f)
                    if best_opt_q is None or r_ij > best_opt_q:
                        best_opt_q = r_ij
                        best_e_f = p_f
        if best_opt_q is None or best_e_f is None:
            return {
                "ratio": float("nan"),
                "dual_ub": float("nan"),
                "primal_lb": float("nan"),
                "primal_witness_E": float("nan"),
                "rel_gap": float("nan"),
                "abs_gap": float("nan"),
                "status": "infeasible",
            }
        primal_lb_d, dual_ub_d = _fraction_to_float64_interval(best_opt_q)
        rel_gap_d = (
            float(abs(dual_ub_d - primal_lb_d) / abs(dual_ub_d))
            if (math.isfinite(dual_ub_d) and abs(dual_ub_d) > 0.0)
            else (0.0 if (primal_lb_d == 0.0 and dual_ub_d == 0.0) else float("inf"))
        )
        abs_gap_d = (
            float(abs(dual_ub_d - primal_lb_d))
            if (math.isfinite(dual_ub_d) and math.isfinite(primal_lb_d))
            else float("inf")
        )
        is_unc_diag = (min(e_f) >= p_f) and (min(e_f) > 0)
        if math.isfinite(primal_lb_d) and math.isfinite(dual_ub_d) and primal_lb_d > dual_ub_d:
            st_d = "bound_inversion_warning"
        elif (
            not math.isfinite(primal_lb_d)
            or not math.isfinite(dual_ub_d)
            or not math.isfinite(rel_gap_d)
            or rel_gap_d > 1e-6
        ):
            st_d = "indeterminate_ill_conditioned" if is_unc_diag else "indeterminate_interior_gap"
        else:
            st_d = "unconstrained" if is_unc_diag else "primal_dual_certified"
        return {
            "ratio": dual_ub_d,
            "dual_ub": dual_ub_d,
            "primal_lb": primal_lb_d,
            "primal_witness_E": float(best_e_f),
            "rel_gap": rel_gap_d,
            "abs_gap": abs_gap_d,
            "status": st_d,
        }

    # Unconstrained case (non-diagonal): strict feasibility on original (H_E, p_min) without additive slack.
    # Independently build rounding-safe primal_lb and residual-certified dual_ub, scale outward to
    # final binary64 units, and gate certification on the post-scaling relative gap!
    if is_diag_E:
        _diag_e_min_f = min(Fraction(float(H_E[i, i].real)) for i in range(d))
        _is_unc_nd = (_diag_e_min_f >= Fraction(float(p_min))) and (_diag_e_min_f > 0)
    else:
        _is_unc_nd = (float(wE_p[0]) >= p_min_p + 1e-13 * s_E_p) and (float(wE_p[0]) > 0.0)
    if _is_unc_nd:
        cert = certify_loewner_ratio(At, Et)
        c_status = str(cert["status"])
        val_t = float(cert["ratio"])
        val = _scale_back_up(val_t)
        if c_status not in ("exact_support_finite", "numerical_finite", "ill_conditioned"):
            return {
                "ratio": val,
                "dual_ub": float("nan"),
                "primal_lb": float("nan"),
                "primal_witness_E": float("nan"),
                "rel_gap": float("nan"),
                "abs_gap": float("nan"),
                "status": c_status,
            }
        primal_lb_u = -1.0
        wit_e_u = float("nan")
        err_e_u = 0.0 if is_diag_E else 32.0 * d * eps_mach * s_E_p
        err_a_u = 0.0 if is_diag_A else 32.0 * d * eps_mach * s_A_p

        def _try_u(v: np.ndarray) -> None:
            nonlocal primal_lb_u, wit_e_u
            nrm = float(np.linalg.norm(v))
            if nrm <= 0.0:
                return
            vn = v / nrm
            is_coord = bool(np.count_nonzero(vn) == 1)
            err_a_loc = err_a_u if (not is_diag_A or is_coord) else (8.0 * d * eps_mach * s_A_p)
            if is_diag_E and is_coord:
                idx_c = int(np.flatnonzero(vn)[0])
                e_orig_q = Fraction(float(H_E[idx_c, idx_c].real))
                if e_orig_q <= 0:
                    return
                num_p = max(0.0, float((vn.conj() @ H_A_p @ vn).real))
                num_lb_p = max(0.0, num_p - err_a_loc)
                lb_out = (
                    _fraction_ldexp_to_float64_interval(Fraction(num_lb_p) / e_orig_q, exp_A)[0]
                    if num_lb_p > 0.0
                    else 0.0
                )
                if lb_out > primal_lb_u:
                    primal_lb_u = lb_out
                    wit_e_u = float(e_orig_q)
                return
            err_e_loc = err_e_u if (not is_diag_E or is_coord) else (8.0 * d * eps_mach * s_E_p)
            den_p = float((vn.conj() @ H_E_p @ vn).real)
            if ((is_diag_E and den_p > 0.0) or (den_p >= p_min_p + err_e_loc and den_p > 0.0)):
                num_p = max(0.0, float((vn.conj() @ H_A_p @ vn).real))
                num_lb_p = max(0.0, num_p - err_a_loc)
                den_ub_p = den_p + err_e_loc
                lb_out = (
                    _fraction_ldexp_to_float64_interval(Fraction(num_lb_p) / Fraction(den_ub_p), exp_diff)[0]
                    if num_lb_p > 0.0
                    else 0.0
                )
                if lb_out > primal_lb_u:
                    primal_lb_u = lb_out
                    wit_e_u = _ldexp_scalar(den_p, exp_E)

        for i in range(d):
            _try_u(VE[:, i])
        if float(wEt[0]) > 0.0:
            inv_su = 1.0 / np.sqrt(wEt)
            M_u = herm((inv_su[:, None] * (VE.conj().T @ At @ VE)) * inv_su[None, :])
            _, VM_u = linalg.eigh(M_u)
            for col in range(d):
                _try_u(VE @ (inv_su * VM_u[:, col]))
        if primal_lb_u < 0.0:
            primal_lb_u = 0.0

        resid_t = float(np.max(linalg.eigvalsh(herm(At - val_t * Et))))
        eig_err_t = 32.0 * d * eps_mach * (1.0 + val_t)
        lam_min_safe_t = max(pt, max(0.0, float(wEt[0]) - (0.0 if is_diag_E else 32.0 * d * eps_mach)))
        dual_ub_t_u = (
            min(inv_pt_safe, val_t + (max(0.0, resid_t) + eig_err_t) / lam_min_safe_t)
            if lam_min_safe_t > 0.0
            else inv_pt_safe
        )

        dual_ub_u = min(universal_cap, _scale_back_up(dual_ub_t_u)) if math.isfinite(dual_ub_t_u) else universal_cap
        rel_gap_u = _final_rel_gap(primal_lb_u, dual_ub_u, 0.0)
        abs_gap_u = (
            float(abs(dual_ub_u - primal_lb_u))
            if (math.isfinite(dual_ub_u) and math.isfinite(primal_lb_u))
            else float("inf")
        )
        if (not math.isnan(primal_lb_u)) and (not math.isnan(dual_ub_u)) and primal_lb_u > dual_ub_u:
            st_u = "bound_inversion_warning"
        elif (
            c_status == "ill_conditioned"
            or not math.isfinite(primal_lb_u)
            or not math.isfinite(dual_ub_u)
            or not math.isfinite(rel_gap_u)
            or rel_gap_u > 1e-6
            or not math.isfinite(wit_e_u)
        ):
            st_u = "indeterminate_ill_conditioned"
        else:
            st_u = "unconstrained"
        return {
            "ratio": dual_ub_u,
            "dual_ub": dual_ub_u,
            "primal_lb": primal_lb_u,
            "primal_witness_E": wit_e_u,
            "rel_gap": rel_gap_u,
            "abs_gap": abs_gap_u,
            "status": st_u,
        }

    # Zero-floor non-diagonal singular-E case (p_min == 0): vacuous constraint reduces to unconstrained Loewner ratio.
    if float(p_min) == 0.0:
        cert0 = certify_loewner_ratio(H_A, H_E)
        c0_st = str(cert0["status"])
        c0_val = float(cert0["ratio"])
        return {
            "ratio": c0_val,
            "dual_ub": c0_val if math.isinf(c0_val) else float("nan"),
            "primal_lb": float("nan"),
            "primal_witness_E": float("nan"),
            "rel_gap": float("nan"),
            "abs_gap": float("nan"),
            "status": c0_st,
        }

    # General non-diagonal interior S-lemma solve:
    # Form D_E_p = H_E_p - p_min_p I directly in shifted coordinates (Sterbenz-exact on diagonal
    # entries in [p_min_p/2, 2*p_min_p]) so M1 = D_E_p / s_E_p avoids Et - pt*I cancellation.
    D_E_p = herm(H_E_p - p_min_p * I_d)
    s_D_p = float(np.linalg.norm(D_E_p, ord="fro"))
    M1 = D_E_p / s_E_p
    s_M1 = s_D_p / s_E_p
    if is_diag_E:
        diag_d = np.diag(D_E_p).real.astype(np.float64)
        ord_d = np.argsort(diag_d)
        wD_p = diag_d[ord_d]
        VD = np.eye(d, dtype=np.complex128)[:, ord_d]
    else:
        wD_p, VD = linalg.eigh(D_E_p)
    max_M1 = float(wD_p[-1]) / s_E_p
    err_d_p = 0.0 if is_diag_E else 32.0 * d * eps_mach * s_D_p
    err_a_p = 0.0 if is_diag_A else 32.0 * d * eps_mach * s_A_p

    if max_M1 <= 0.0 or (not is_diag_E and max_M1 <= 32.0 * d * eps_mach * s_M1):
        dual_ub_t_nb = ((1.0 + (4.0 * eps_mach if is_both_diag else 64.0 * d * eps_mach)) / pt) if pt > 0.0 else float("inf")
        dual_ub_nb = min(universal_cap, _scale_back_up(dual_ub_t_nb)) if math.isfinite(dual_ub_t_nb) else universal_cap
        return {
            "ratio": dual_ub_nb,
            "dual_ub": dual_ub_nb,
            "primal_lb": 0.0,
            "primal_witness_E": float("nan"),
            "rel_gap": 1.0 if (math.isfinite(dual_ub_nb) and dual_ub_nb > 0.0) else (0.0 if dual_ub_nb == 0.0 else float("inf")),
            "abs_gap": float(abs(dual_ub_nb)) if math.isfinite(dual_ub_nb) else float("inf"),
            "status": "indeterminate_boundary",
        }

    inv_phi = (math.sqrt(5.0) - 1.0) * 0.5
    inv_phi2 = (3.0 - math.sqrt(5.0)) * 0.5
    HI_FINITE_CAP = 1e300

    def min_dual_eig(delta: float) -> tuple[float, float]:
        if not math.isfinite(delta) or delta > HI_FINITE_CAP:
            return float("inf"), float("nan")
        M0 = At - delta * Et
        if not np.all(np.isfinite(M0)):
            return float("inf"), float("nan")

        def f(nu: float) -> float:
            mat = herm(M0 + nu * M1)
            if not np.all(np.isfinite(mat)):
                return float("inf")
            return float(np.max(linalg.eigvalsh(mat)))

        f0 = f(0.0)
        if f0 <= 0.0:
            return f0, 0.0
        # Provable bracket: f(nu) >= -delta + nu * max_M1, so minimizer lies in [0, (1 + delta)/max_M1]
        a = 0.0
        b = 2.0 * (1.0 + delta) / max(1e-300, max_M1)
        if not math.isfinite(b) or b > HI_FINITE_CAP:
            return float("inf"), float("nan")
        # Pure golden-section search on convex unimodal f(nu) avoids Brent's sqrt(eps) ~ 1.5e-8 floor
        h = b - a
        c = a + inv_phi2 * h
        d_pt = a + inv_phi * h
        fc = f(c)
        fd = f(d_pt)
        for _ in range(78):
            if fc < fd:
                b = d_pt
                d_pt = c
                fd = fc
                h = inv_phi * h
                c = a + inv_phi2 * h
                fc = f(c)
            else:
                a = c
                c = d_pt
                fc = fd
                h = inv_phi * h
                d_pt = a + inv_phi * h
                fd = f(d_pt)
            if h <= 1e-15 * max(1.0, abs(a) + abs(b)):
                break
        if fc <= fd:
            nu_opt, f_opt = c, fc
        else:
            nu_opt, f_opt = d_pt, fd
        if f0 <= f_opt:
            return f0, 0.0
        return float(f_opt), float(nu_opt)

    # Scale-invariant geometric bracketing + relative-tolerance bisection on normalized delta_t
    hi_cap = min(inv_pt_safe, HI_FINITE_CAP)
    bracket_ok = True
    f_1, nu_1 = min_dual_eig(1.0)
    if f_1 <= 0.0:
        lo, hi = 0.0, 1.0
        best_f, best_nu = f_1, nu_1
    else:
        lo = 1.0
        hi = min(hi_cap, 2.0)
        best_f, best_nu = float("inf"), float("nan")
        while True:
            f_h, nu_h = min_dual_eig(hi)
            if f_h <= 0.0:
                best_f, best_nu = f_h, nu_h
                break
            if hi >= hi_cap or not math.isfinite(hi) or not math.isfinite(f_h):
                bracket_ok = False
                best_f, best_nu = f_h, nu_h
                break
            lo = hi
            hi = min(hi_cap, 2.0 * hi)
    if bracket_ok:
        for _ in range(80):
            if not math.isfinite(hi) or hi - lo <= 1e-14 * max(1e-300, hi):
                break
            mid = 0.5 * (lo + hi)
            f_mid, nu_mid = min_dual_eig(mid)
            if f_mid <= 0.0:
                hi = mid
                best_nu = nu_mid
                best_f = f_mid
            else:
                lo = mid

    # One-sided Weyl-safe dual upper bound from actual max eigenvalue at (hi, best_nu)
    if bracket_ok and math.isfinite(hi) and math.isfinite(best_nu):
        f_hi, nu_hi_val = min_dual_eig(hi)
        if f_hi <= best_f or not math.isfinite(best_f):
            best_f, best_nu = f_hi, nu_hi_val
        M_dual = herm(At - hi * Et + best_nu * M1)
        if np.all(np.isfinite(M_dual)):
            r_dual = float(np.max(linalg.eigvalsh(M_dual)))
            err_eig_dual = 32.0 * d * eps_mach * (1.0 + hi + best_nu * s_M1)
            dual_ub_t = min(inv_pt_safe, hi + (max(0.0, r_dual) + err_eig_dual) / pt) if pt > 0.0 else float("inf")
        else:
            bracket_ok = False
            dual_ub_t = inv_pt_safe
            M_dual = None
    else:
        bracket_ok = False
        dual_ub_t = inv_pt_safe
        M_dual = None

    # One-sided rounding-safe feasible primal lower bound strictly verified on D_E_p = H_E_p - p_min_p I:
    # (1) Single eigenvectors & 2-eigenvector mixtures of D_E_p (exact eigenvectors even near edge),
    # (2) Complementary-slackness active eigenspace of M* = At - hi*Et + best_nu*M1.
    primal_lb_out = 0.0
    wit_e_out = float("nan")
    p_min_q_int = Fraction(float(p_min))

    def try_orig_witness(v: np.ndarray) -> None:
        nonlocal primal_lb_out, wit_e_out
        nrm = float(np.linalg.norm(v))
        if nrm <= 0.0:
            return
        vn = v / nrm
        is_coord = bool(np.count_nonzero(vn) == 1)
        err_a_loc = err_a_p if (not is_diag_A or is_coord) else (8.0 * d * eps_mach * s_A_p)
        if is_diag_E and is_coord:
            idx_c = int(np.flatnonzero(vn)[0])
            e_orig_q = Fraction(float(H_E[idx_c, idx_c].real))
            if e_orig_q < p_min_q_int or e_orig_q <= 0:
                return
            num_p = max(0.0, float((vn.conj() @ H_A_p @ vn).real))
            num_lb_p = max(0.0, num_p - err_a_loc)
            lb_out = (
                _fraction_ldexp_to_float64_interval(Fraction(num_lb_p) / e_orig_q, exp_A)[0]
                if num_lb_p > 0.0
                else 0.0
            )
            if not math.isfinite(wit_e_out) or lb_out > primal_lb_out:
                primal_lb_out = lb_out
                wit_e_out = float(e_orig_q)
            return
        err_v_d = err_d_p if (not is_diag_E or is_coord) else (8.0 * d * eps_mach * s_D_p)
        slack_p = float((vn.conj() @ D_E_p @ vn).real)
        den_p = p_min_p + slack_p
        if slack_p >= err_v_d and den_p > 0.0 and (p_min_p > 0.0 or slack_p > 0.0):
            if is_diag_E:
                err_e_loc = 0.0 if is_coord else (8.0 * d * eps_mach * s_E_p)
            else:
                err_e_loc = 8.0 * d * eps_mach * den_p + err_d_p
            num_p = max(0.0, float((vn.conj() @ H_A_p @ vn).real))
            num_lb_p = max(0.0, num_p - err_a_loc)
            den_ub_p = den_p + err_e_loc
            lb_out = (
                _fraction_ldexp_to_float64_interval(Fraction(num_lb_p) / Fraction(den_ub_p), exp_diff)[0]
                if num_lb_p > 0.0
                else 0.0
            )
            if not math.isfinite(wit_e_out) or lb_out > primal_lb_out:
                primal_lb_out = lb_out
                wit_e_out = _ldexp_scalar(den_p, exp_E)

    for i in range(d):
        if float(wD_p[i]) >= err_d_p:
            try_orig_witness(VD[:, i])
    A_eig_D = herm(VD.conj().T @ H_A_p @ VD)
    for i in range(d):
        if float(wD_p[i]) <= err_d_p:
            continue
        for j in range(d):
            if float(wD_p[j]) >= err_d_p:
                continue
            de_d = float(wD_p[i]) - float(wD_p[j])
            w = (err_d_p - float(wD_p[j])) / de_d
            a_ij = complex(A_eig_D[i, j])
            ph = np.exp(-1j * math.atan2(a_ij.imag, a_ij.real)) if abs(a_ij) > 0.0 else 1.0
            for w_raw in (w, w * (1.0 + 1e-14), w * (1.0 + 1e-12), w + 1e-15, w + 1e-14, w + 1e-12):
                wf = min(1.0, max(0.0, w_raw))
                try_orig_witness(math.sqrt(wf) * VD[:, i] + math.sqrt(1.0 - wf) * ph * VD[:, j])

    if M_dual is not None:
        wM, VM = linalg.eigh(M_dual)
        top_M = wM >= float(wM[-1]) - 1e-9
        V_act = VM[:, top_M]
        D_act = herm(V_act.conj().T @ D_E_p @ V_act)
        wDa, VDa = linalg.eigh(D_act)
        if float(wDa[-1]) >= err_d_p - 1e-13 * max(s_D_p, 1e-300):
            if float(wDa[0]) >= err_d_p:
                for col in range(V_act.shape[1]):
                    try_orig_witness(V_act @ VDa[:, col])
            else:
                v_lo = V_act @ VDa[:, 0]
                v_hi = V_act @ VDa[:, -1]
                d_lo = float((v_lo.conj() @ D_E_p @ v_lo).real)
                d_hi = float((v_hi.conj() @ D_E_p @ v_hi).real)
                if d_hi > err_d_p and d_hi > d_lo:
                    w = (err_d_p - d_lo) / (d_hi - d_lo)
                    a_cross = complex(v_hi.conj() @ H_A_p @ v_lo)
                    phase = np.exp(-1j * math.atan2(a_cross.imag, a_cross.real)) if abs(a_cross) > 0.0 else 1.0
                    for w_raw in (w, w * (1.0 + 1e-14), w * (1.0 + 1e-12), w + 1e-15, w + 1e-14, w + 1e-12):
                        wf = min(1.0, max(0.0, w_raw))
                        v = math.sqrt(wf) * v_hi + math.sqrt(1.0 - wf) * phase * v_lo
                        try_orig_witness(v)

    dual_ub = (
        min(universal_cap, _scale_back_up(dual_ub_t))
        if (bracket_ok and math.isfinite(dual_ub_t))
        else universal_cap
    )
    rel_gap = _final_rel_gap(primal_lb_out, dual_ub, 0.0)
    nu_hi_hf = 2.0 * (1.0 + hi) / max(1e-300, max_M1) if (bracket_ok and math.isfinite(hi)) else float("inf")
    if bracket_ok and math.isfinite(nu_hi_hf) and nu_hi_hf <= HI_FINITE_CAP and (not math.isfinite(wit_e_out) or rel_gap > 1e-10):
        # Hellmann-Feynman monotone derivative bisection on g(nu) = <v_top(nu)|M1|v_top(nu)>
        # localizes nu* to O(eps_mach) (avoiding O(sqrt(eps_mach)) golden-section primal loss
        # on generic non-commuting 1D active eigenspaces).
        nu_lo = 0.0
        nu_hi = nu_hi_hf
        v_neg: np.ndarray | None = None
        v_pos: np.ndarray | None = None
        for _ in range(68):
            nu_mid = 0.5 * (nu_lo + nu_hi)
            _, VMm = linalg.eigh(herm(At - hi * Et + nu_mid * M1))
            v_mid = VMm[:, -1]
            s_mid = float((v_mid.conj() @ M1 @ v_mid).real)
            if s_mid < 0.0:
                nu_lo = nu_mid
                v_neg = v_mid
            else:
                nu_hi = nu_mid
                v_pos = v_mid
                try_orig_witness(v_mid)
            if nu_hi - nu_lo <= 1e-15 * max(1.0, abs(nu_hi)):
                break
        # Check final active eigenspace at nu_hi and straddling mixtures (v_pos/v_neg, v_neg/VD[:,-1])
        wM_hf, VM_hf = linalg.eigh(herm(At - hi * Et + nu_hi * M1))
        for col in range(d - 1, -1, -1):
            if float(wM_hf[col]) < float(wM_hf[-1]) - 1e-9:
                break
            try_orig_witness(VM_hf[:, col])
        pairs_hf: list[tuple[np.ndarray, np.ndarray]] = []
        if v_neg is not None and v_pos is not None:
            pairs_hf.append((v_neg, v_pos))
        if v_neg is not None:
            pairs_hf.append((v_neg, VD[:, -1]))
        if v_pos is not None:
            pairs_hf.append((v_pos, VD[:, -1]))
        for v_a, v_b in pairs_hf:
            d_a = float((v_a.conj() @ D_E_p @ v_a).real)
            d_b = float((v_b.conj() @ D_E_p @ v_b).real)
            if d_a > d_b:
                v_a, v_b, d_a, d_b = v_b, v_a, d_b, d_a
            if d_b >= err_d_p and d_a < err_d_p and d_b > d_a:
                # Project out overlap so v_p is orthogonal to v_a
                ov = complex(v_a.conj() @ v_b)
                v_p = v_b - ov * v_a
                np_nrm = float(np.linalg.norm(v_p))
                if np_nrm > 1e-14:
                    v_p = v_p / np_nrm
                    # Solve <cos t v_a + sin t e^{i phi} v_p | D_E_p | ...> = err_d_p on exact 2D subspace
                    V2 = np.column_stack([v_a, v_p])
                    D2 = herm(V2.conj().T @ D_E_p @ V2)
                    wD2, VD2 = linalg.eigh(D2)
                    if float(wD2[1]) >= err_d_p and float(wD2[0]) < err_d_p:
                        u_lo = V2 @ VD2[:, 0]
                        u_hi = V2 @ VD2[:, 1]
                        dl2, dh2 = float(wD2[0]), float(wD2[1])
                        w2 = (err_d_p - dl2) / (dh2 - dl2)
                        ac2 = complex(u_hi.conj() @ H_A_p @ u_lo)
                        ph2 = np.exp(-1j * math.atan2(ac2.imag, ac2.real)) if abs(ac2) > 0.0 else 1.0
                        for wr in (w2, w2 * (1.0 + 1e-14), w2 * (1.0 + 1e-12), w2 + 1e-15, w2 + 1e-14, w2 + 1e-12):
                            wf2 = min(1.0, max(0.0, wr))
                            try_orig_witness(math.sqrt(wf2) * u_hi + math.sqrt(1.0 - wf2) * ph2 * u_lo)
        rel_gap = _final_rel_gap(primal_lb_out, dual_ub, 0.0)

    primal_lb = primal_lb_out
    rel_gap = _final_rel_gap(primal_lb, dual_ub, 0.0)
    abs_gap = float(abs(dual_ub - primal_lb)) if (math.isfinite(dual_ub) and math.isfinite(primal_lb)) else float("inf")
    if (not math.isnan(primal_lb)) and (not math.isnan(dual_ub)) and primal_lb > dual_ub:
        st_int = "bound_inversion_warning"
    elif (
        bracket_ok
        and math.isfinite(wit_e_out)
        and math.isfinite(primal_lb)
        and math.isfinite(dual_ub)
        and math.isfinite(rel_gap)
        and rel_gap <= 1e-6
    ):
        st_int = "primal_dual_certified"
    else:
        st_int = "indeterminate_interior_gap"
    return {
        "ratio": dual_ub,
        "dual_ub": dual_ub,
        "primal_lb": primal_lb,
        "primal_witness_E": wit_e_out,
        "rel_gap": rel_gap,
        "abs_gap": abs_gap,
        "status": st_int,
    }


def floor_regularized_loewner_ratio(
    A: np.ndarray,
    E: np.ndarray,
    p_min: float,
    allow_indeterminate: bool = False,
) -> float:
    """Scalar wrapper around doubly scale-normalized certify_floor_regularized_loewner_ratio."""
    cert = certify_floor_regularized_loewner_ratio(A, E, p_min)
    st = str(cert["status"])
    if st in ("bound_inversion_warning", "indeterminate_nonfinite"):
        return float("nan")
    if not allow_indeterminate and st.startswith("indeterminate"):
        return float("nan")
    return float(cert["ratio"])


def generalized_max_ratio(
    A: np.ndarray,
    E: np.ndarray,
    tol: float = 1e-12,
    leak_tol: float | None = None,
    exact_support_mask: np.ndarray | None = None,
    strict_status: bool = False,
) -> float:
    """
    Smallest delta >= 0 such that A <= delta * E in Loewner order (up to tolerance tol).
    Returns NaN (never a misleading finite scalar such as 0.0) whenever `certify_loewner_ratio`
    reports 'indeterminate_kernel' or 'indeterminate_support_rank' (and for all 'indeterminate*'
    statuses when `strict_status=True`). For full conditioning & mixed-bound diagnostics, call
    `certify_loewner_ratio`.
    """
    cert = certify_loewner_ratio(
        A, E, tol=tol, leak_tol=leak_tol, exact_support_mask=exact_support_mask
    )
    st = str(cert["status"])
    if st in ("indeterminate_kernel", "indeterminate_support_rank", "indeterminate_underflow", "indeterminate_nonfinite"):
        return float("nan")
    if strict_status and st.startswith("indeterminate"):
        return float("nan")
    return float(cert["ratio"])


def cp_apply(kraus: list[np.ndarray], rho: np.ndarray) -> np.ndarray:
    out = np.zeros_like(rho, dtype=np.complex128)
    for K in kraus:
        out += K @ rho @ K.conj().T
    return herm(out)


def cp_dual(kraus: list[np.ndarray], X: np.ndarray) -> np.ndarray:
    out = np.zeros_like(X, dtype=np.complex128)
    for K in kraus:
        out += K.conj().T @ X @ K
    return herm(out)


def branch_effect(kraus: list[np.ndarray]) -> np.ndarray:
    d = kraus[0].shape[1]
    return cp_dual(kraus, np.eye(d, dtype=np.complex128))


def build_gamma_matrices(D: int) -> list[np.ndarray]:
    """
    Real symmetric Clifford generators {gamma^I, gamma^J} = 2 delta^{IJ} I_{n_F}:
      D=2 -> n_F=2, D=3 -> n_F=4, D=5 -> n_F=8, D=9 -> n_F=16.
    """
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    is2 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    i2 = np.eye(2, dtype=np.float64)
    if D == 2:
        mats = [s3, s1]
    elif D == 3:
        mats = [np.kron(s3, i2), np.kron(s1, s3), np.kron(s1, s1)]
    elif D == 5:
        # 8x8 real symmetric SO(5) gammas from 4x4 quaternion representation E_0..E_3
        # obeying E_a E_b^T + E_b E_a^T = 2 delta_{ab} I_4.
        I4 = np.eye(4, dtype=np.float64)
        q1 = np.kron(is2, s3)
        q2 = np.kron(is2, s1)
        q3 = np.kron(i2, is2)
        Es = [I4, q1, q2, q3]
        Z4 = np.zeros((4, 4), dtype=np.float64)
        mats = [np.block([[Z4, E], [E.T, Z4]]) for E in Es] + [np.block([[I4, Z4], [Z4, -I4]])]
    elif D == 9:
        # 16x16 real symmetric SO(9) gammas from 8x8 Hurwitz-Radon representation E_0..E_7
        # (I_8 plus 7 skew-symmetric pairwise anticommuting matrices).
        e_list = [
            np.kron(is2, np.kron(i2, i2)),
            np.kron(s3, np.kron(is2, i2)),
            np.kron(s1, np.kron(is2, s3)),
            np.kron(s1, np.kron(is2, s1)),
            np.kron(s3, np.kron(s3, is2)),
            np.kron(s3, np.kron(s1, is2)),
            np.kron(s1, np.kron(i2, is2)),
        ]
        I8 = np.eye(8, dtype=np.float64)
        Z8 = np.zeros((8, 8), dtype=np.float64)
        Es8 = [I8] + e_list
        mats = [np.block([[Z8, E], [E.T, Z8]]) for E in Es8] + [np.block([[I8, Z8], [Z8, -I8]])]
    else:
        raise ValueError(f"Unsupported D={D}")

    n_F = mats[0].shape[0]
    for a in range(D):
        assert np.linalg.norm(mats[a] - mats[a].T) < 1e-14
        for b in range(D):
            ac = mats[a] @ mats[b] + mats[b] @ mats[a]
            target = (2.0 if a == b else 0.0) * np.eye(n_F)
            assert np.linalg.norm(ac - target) < 1e-13
    return mats


def build_majorana_fock(n_modes: int) -> list[np.ndarray]:
    """
    Jordan-Wigner realization of 2*n_modes Hermitian Majorana operators on C^{2^{n_modes}}
    obeying {M_a, M_b} = delta_{ab} I (so M_a^2 = (1/2) I, matching canonical
    H_ferm = (1/2) Psi^T M_F Psi convention).
    """
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)

    ops: list[np.ndarray] = []
    inv_s2 = 1.0 / math.sqrt(2.0)
    for k in range(n_modes):
        for p in (sx, sy):
            factors = [sz] * k + [p] + [i2] * (n_modes - 1 - k)
            M = factors[0]
            for f in factors[1:]:
                M = np.kron(M, f)
            ops.append(inv_s2 * M)
    return ops


def build_su2_generators(j: float) -> list[np.ndarray]:
    """Hermitian SU(2) spin-j generators J1, J2, J3 obeying [J_a, J_b] = i eps_{abc} J_c."""
    dim = int(round(2 * j + 1))
    m_vals = np.array([j - k for k in range(dim)], dtype=np.float64)
    Jp = np.zeros((dim, dim), dtype=np.complex128)
    for k in range(dim - 1):
        m = m_vals[k + 1]
        Jp[k, k + 1] = math.sqrt(j * (j + 1.0) - m * (m + 1.0))
    J1 = 0.5 * (Jp + Jp.conj().T)
    J2 = -0.5j * (Jp - Jp.conj().T)
    J3 = np.diag(m_vals).astype(np.complex128)
    return [J1, J2, J3]


def gell_mann_orthonormal() -> list[np.ndarray]:
    """8 orthonormal Hermitian SU(3) generators Tr(T^A T^B) = delta^{AB}."""
    raw = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=np.complex128),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=np.complex128),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=np.complex128),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.complex128),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=np.complex128),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=np.complex128) / math.sqrt(3.0),
    ]
    return [M / math.sqrt(2.0) for M in raw]


class _ScaledHermAccum:
    """Bucketed exponent-scaled Hermitian PSD accumulator immune to subnormal/order/multi-factor underflow."""
    __slots__ = ("d", "buckets")
    BUCKET_WIDTH = 500

    def __init__(self, d: int) -> None:
        self.d = d
        self.buckets: dict[int, np.ndarray] = {}

    def add_scaled(self, term: np.ndarray, e_term: int) -> None:
        max_a = float(np.max(np.abs(term))) if term.size else 0.0
        if max_a <= 0.0:
            return
        _, ea = math.frexp(max_a)
        e_tot = e_term + ea
        if -250 <= e_tot <= 250:
            b = 0
        else:
            b = e_tot // self.BUCKET_WIDTH
        shift = e_term - b * self.BUCKET_WIDTH
        t_b = term if shift == 0 else _ldexp_array(term, shift)
        if b in self.buckets:
            self.buckets[b] = self.buckets[b] + t_b
        else:
            self.buckets[b] = t_b.copy()

    def add_gram(self, wk: float, W: np.ndarray) -> None:
        if wk <= 0.0:
            return
        max_w = float(np.max(np.abs(W))) if W.size else 0.0
        if max_w <= 0.0:
            return
        if (2.0 ** (-100) <= wk <= 2.0 ** 100) and (2.0 ** (-100) <= max_w <= 2.0 ** 100):
            self.add_scaled(wk * (W.conj().T @ W), 0)
            return
        mw, ew = math.frexp(wk)
        _, ea = math.frexp(max_w)
        W_s = _ldexp_array(W, -ea)
        self.add_scaled((2.0 * mw) * (W_s.conj().T @ W_s), (ew - 1) + 2 * ea)

    def add_accum(self, other: "_ScaledHermAccum") -> None:
        for b, mat_b in other.buckets.items():
            if b in self.buckets:
                self.buckets[b] = self.buckets[b] + mat_b
            else:
                self.buckets[b] = mat_b.copy()

    def as_scaled(self) -> tuple[np.ndarray, int]:
        if not self.buckets:
            return np.zeros((self.d, self.d), dtype=np.complex128), 0
        if len(self.buckets) == 1 and 0 in self.buckets:
            return herm(self.buckets[0]), 0
        active: list[tuple[int, int, np.ndarray]] = []
        for b, mat_b in self.buckets.items():
            mb = float(np.max(np.abs(mat_b)))
            if mb > 0.0:
                eb = b * self.BUCKET_WIDTH + math.frexp(mb)[1]
                active.append((eb, b, mat_b))
        if not active:
            return np.zeros((self.d, self.d), dtype=np.complex128), 0
        active.sort(key=lambda t: t[0], reverse=True)
        e_ref = active[0][0] - 1
        if -250 <= e_ref <= 250 and all(b == 0 for _, b, _ in active):
            return herm(active[0][2]), 0
        out = np.zeros((self.d, self.d), dtype=np.complex128)
        for eb, b, mat_b in active:
            if eb - e_ref < -1100:
                continue
            out = out + _ldexp_array(mat_b, b * self.BUCKET_WIDTH - e_ref)
        return herm(out), e_ref

    def to_float64(self) -> np.ndarray:
        mat_s, e_ref = self.as_scaled()
        if e_ref == 0:
            return mat_s
        return herm(_ldexp_array(mat_s, e_ref))


def eval_comb_full(
    U_se: np.ndarray,
    rho_E: np.ndarray,
    dS: int,
    dE: int,
    proj_S: list[np.ndarray],
    bath_ensemble: tuple[np.ndarray, np.ndarray] | None = None,
) -> dict[str, Any]:
    """
    Exact 2-step fresh-bath vs. retained-bath process-tensor comb evaluator.
    Computes:
      - Single-step effects E_x
      - Fresh 2-step POVM A_fr[x, y] = I_x^dag(E_y)
      - Retained 2-step comb POVM A_ret[x, y] = Tr_E[(I x rho_E) U^H (P_x x I) U^H (P_y x I) U (P_x x I) U]
      - Exact forward/backward relative-CPL errors (fresh & comb)
      - BOTH worst-case all-input Bayesian retrodiction error eta_B_comb (sup_v)
        AND maximally-mixed-prior average retrodiction error eta_B_bar_comb!
      - Additive unnormalized joint-consistency errors (fresh & comb)
      - Bath-weight resolution and Loewner status diagnostics (never silently drops tiny
        strictly positive bath weights w > 0 on diagonal or general mixed bath inputs).
    """
    M = len(proj_S)
    bath_rank_unresolved = False
    if bath_ensemble is not None:
        w_pos, V_pos = bath_ensemble
        w_pos = np.asarray(w_pos, dtype=np.float64)
        V_pos = np.asarray(V_pos, dtype=np.complex128)
        n_eig = len(w_pos)
    else:
        H_rho = herm(rho_E)
        if _is_exact_diagonal(H_rho):
            w_diag = np.diag(H_rho).real.astype(np.float64)
            pos = w_diag > 0.0
            w_pos = w_diag[pos]
            V_pos = np.eye(dE, dtype=np.complex128)[:, pos]
            w_max = float(np.max(w_pos)) if len(w_pos) else 0.0
            bath_rank_unresolved = bool(
                np.any(w_diag < -1e-14 * max(1.0, w_max))
                or (w_max > 0.0 and np.any(w_pos <= 1e-12 * w_max))
            )
        else:
            rho_raw = np.asarray(rho_E, dtype=np.complex128)
            wE, VE = linalg.eigh(H_rho)
            w_max = float(np.max(wE)) if len(wE) else 0.0
            exact_pure_ok = False
            if np.all(np.isfinite(rho_raw)) and np.array_equal(H_rho @ H_rho, H_rho) and w_max > 0.0:
                j_max = int(np.argmax(np.diag(rho_raw).real))
                h_jj_f = float(rho_raw[j_max, j_max].real)
                if h_jj_f > 0.0:
                    # Exact binary-rational (Fraction) rank-1 Hermitian idempotence check (R11):
                    # prevents float64-rounded rank-2 matrices (e.g. det ~ 1.92e-17 > 0) from
                    # being certified pure with bath_rank_unresolved=False.
                    exact_herm = bool(
                        np.all(np.diag(rho_raw).imag == 0.0)
                        and np.array_equal(rho_raw.real, rho_raw.real.T)
                        and np.array_equal(rho_raw.imag, -rho_raw.imag.T)
                    )
                    if exact_herm and sum(Fraction(float(rho_raw[i, i].real)) for i in range(dE)) == Fraction(1):
                        h_jj_q = Fraction(h_jj_f)
                        col_r = [Fraction(float(rho_raw[i, j_max].real)) for i in range(dE)]
                        col_m = [Fraction(float(rho_raw[i, j_max].imag)) for i in range(dE)]
                        rank1_exact = True
                        for i in range(dE):
                            ri, mi = col_r[i], col_m[i]
                            for k in range(i, dE):
                                rk, mk = col_r[k], col_m[k]
                                if (
                                    h_jj_q * Fraction(float(rho_raw[i, k].real)) != ri * rk + mi * mk
                                    or h_jj_q * Fraction(float(rho_raw[i, k].imag)) != mi * rk - ri * mk
                                ):
                                    rank1_exact = False
                                    break
                            if not rank1_exact:
                                break
                        if rank1_exact:
                            v_exact = rho_raw[:, j_max] / math.sqrt(h_jj_f)
                            if np.array_equal(np.outer(v_exact, v_exact.conj()), H_rho):
                                w_pos = np.array([1.0], dtype=np.float64)
                                V_pos = v_exact[:, None]
                                bath_rank_unresolved = False
                                exact_pure_ok = True
            if not exact_pure_ok:
                pos = wE > 0.0
                w_pos = wE[pos]
                V_pos = VE[:, pos]
                act_idx = np.where(np.any(H_rho != 0.0, axis=1) | np.any(H_rho != 0.0, axis=0))[0]
                if len(act_idx) == dE:
                    wE_act = wE
                elif len(act_idx) > 0:
                    wE_act = linalg.eigvalsh(herm(H_rho[np.ix_(act_idx, act_idx)]))
                else:
                    wE_act = np.array([], dtype=np.float64)
                bath_rank_unresolved = bool(
                    np.any(wE < -1e-14 * max(1.0, w_max))
                    or (w_max > 0.0 and np.any(w_pos <= 1e-12 * w_max))
                    or (w_max > 0.0 and len(wE_act) > 0 and np.any(np.abs(wE_act) <= 1e-12 * w_max))
                )
        n_eig = len(w_pos)

    # V1[k] = U_se @ (I_S x |e_k>) of shape (dS*dE, dS)
    I_S = np.eye(dS, dtype=np.complex128)
    zero_S = np.zeros((dS, dS), dtype=np.complex128)
    Es_acc = [_ScaledHermAccum(dS) for _ in range(M)]
    A_fr_acc = [[_ScaledHermAccum(dS) for _ in range(M)] for _ in range(M)]
    A_ret_acc = [[_ScaledHermAccum(dS) for _ in range(M)] for _ in range(M)]

    # First pass: compute Wx_k and single-step effects E_x via exponent-scaled accumulators
    Wx_all: list[list[np.ndarray]] = [[None] * n_eig for _ in range(M)]  # type: ignore
    for k in range(n_eig):
        wk = float(w_pos[k])
        vk = V_pos[:, k]
        # Build (I_S x |vk>)
        embed = np.zeros((dS * dE, dS), dtype=np.complex128)
        for a in range(dS):
            embed[a * dE:(a + 1) * dE, a] = vk
        V1 = U_se @ embed
        V1_3 = V1.reshape(dS, dE, dS)
        for x in range(M):
            Wx = np.einsum("ij,jeb->ieb", proj_S[x], V1_3).reshape(dS * dE, dS)
            Wx_all[x][k] = Wx
            Es_acc[x].add_gram(wk, Wx)

    Es = [acc.to_float64() for acc in Es_acc]
    if M > 0:
        assert np.linalg.norm(sum(Es, zero_S.copy()) - I_S) < 1e-11

    # Second pass: compute fresh A_fr and retained comb A_ret, accumulating exponent-normalized
    # final-outcome traces (immune to subnormal wk * ||Wxy||_F^2 underflow under degenerate-basis rotation).
    den_terms_x: list[list[tuple[float, int]]] = [[] for _ in range(M)]
    num_terms_x: list[list[tuple[float, int]]] = [[] for _ in range(M)]
    same_terms_x: list[list[tuple[float, int]]] = [[] for _ in range(M)]

    def _norm2_scaled(arr: np.ndarray) -> tuple[float, int]:
        max_a = float(np.max(np.abs(arr)))
        if max_a <= 0.0:
            return 0.0, 0
        if max_a < 1e-140 or max_a > 1e140:
            _, ea = math.frexp(max_a)
            arr_s = _ldexp_array(arr, -ea)
            n2_s = float(np.sum(arr_s.real * arr_s.real + arr_s.imag * arr_s.imag))
            mn, en = math.frexp(n2_s)
            return mn, en + 2 * ea
        n2 = float(np.sum(arr.real * arr.real + arr.imag * arr.imag))
        if n2 <= 0.0:
            return 0.0, 0
        return math.frexp(n2)

    def _sum_scaled_terms(terms: list[tuple[float, int]]) -> tuple[float, int]:
        if not terms:
            return 0.0, 0
        e_max = max(e for _, e in terms)
        acc = math.fsum(m * math.ldexp(1.0, e - e_max) for m, e in terms if e - e_max >= -1100)
        if acc <= 0.0:
            return 0.0, 0
        ma, ea = math.frexp(acc)
        return ma, e_max + ea

    Es_scaled_list = [acc.as_scaled() for acc in Es_acc]

    for k in range(n_eig):
        wk = float(w_pos[k])
        mw, ew = math.frexp(wk) if wk > 0.0 else (0.0, 0)
        for x in range(M):
            Wx = Wx_all[x][k]
            Wx3 = Wx.reshape(dS, dE, dS)
            max_wx = float(np.max(np.abs(Wx3))) if Wx3.size else 0.0
            if max_wx > 0.0 and not (2.0 ** (-100) <= max_wx <= 2.0 ** 100):
                _, ea_wx = math.frexp(max_wx)
                Wx3_s = _ldexp_array(Wx3, -ea_wx)
            else:
                ea_wx = 0
                Wx3_s = Wx3
            UWx3 = (U_se @ Wx).reshape(dS, dE, dS)
            for y in range(M):
                if wk > 0.0 and max_wx > 0.0:
                    Ey_s, e_Ey = Es_scaled_list[y]
                    A_fr_acc[x][y].add_scaled(
                        (2.0 * mw) * np.einsum("iea,ij,jeb->ab", Wx3_s.conj(), Ey_s, Wx3_s),
                        (ew - 1) + 2 * ea_wx + e_Ey,
                    )
                Wxy = np.einsum("ij,jeb->ieb", proj_S[y], UWx3).reshape(dS * dE, dS)
                if wk > 0.0:
                    A_ret_acc[x][y].add_gram(wk, Wxy)
                    mn, en = _norm2_scaled(Wxy)
                    if mn > 0.0:
                        den_terms_x[y].append((mw * mn, ew + en))
                        if x != y:
                            num_terms_x[y].append((mw * mn, ew + en))
                        else:
                            same_terms_x[y].append((mw * mn, ew + en))

    A_fr = [[A_fr_acc[x][y].to_float64() for y in range(M)] for x in range(M)]
    A_ret = [[A_ret_acc[x][y].to_float64() for y in range(M)] for x in range(M)]

    loewner_statuses: list[str] = []

    def _cert_scaled_branch(A_acc: _ScaledHermAccum, E_acc: _ScaledHermAccum) -> tuple[float, str]:
        A_s, eA = A_acc.as_scaled()
        E_s, eE = E_acc.as_scaled()
        c = certify_loewner_ratio(A_s, E_s, exp_A_shift=eA, exp_E_shift=eE)
        st = str(c["status"])
        loewner_statuses.append(st)
        if st in ("indeterminate_kernel", "indeterminate_support_rank", "indeterminate_underflow", "indeterminate_nonfinite"):
            return float("nan"), st
        return float(c["ratio"]), st

    def _agg_branches(pairs: list[tuple[float, str]]) -> float:
        if not pairs:
            return float("nan")
        has_hard_nan = any(math.isnan(v) and st != "indeterminate_underflow" for v, st in pairs)
        if has_hard_nan:
            return float("nan")
        non_uf = [v for v, st in pairs if st != "indeterminate_underflow"]
        has_uf = any(st == "indeterminate_underflow" for _, st in pairs)
        if has_uf:
            # An underflow branch is strictly < 2^-1074; only propagate NaN if no other branch dominates it.
            if non_uf and max(non_uf) >= 2.0 ** (-1000):
                return float(max(non_uf))
            return float("nan")
        return float(max(non_uf))

    def _sum_accums(accs: list[_ScaledHermAccum]) -> _ScaledHermAccum:
        tot = _ScaledHermAccum(dS)
        for a in accs:
            tot.add_accum(a)
        return tot

    fresh_dF = _agg_branches([
        _cert_scaled_branch(_sum_accums([A_fr_acc[x][y] for y in range(M) if y != x]), Es_acc[x])
        for x in range(M)
    ]) if M > 0 else float("nan")
    fresh_dB = _agg_branches([
        _cert_scaled_branch(_sum_accums([A_fr_acc[y][x] for y in range(M) if y != x]), Es_acc[x])
        for x in range(M)
    ]) if M > 0 else float("nan")
    comb_dF = _agg_branches([
        _cert_scaled_branch(_sum_accums([A_ret_acc[x][y] for y in range(M) if y != x]), Es_acc[x])
        for x in range(M)
    ]) if M > 0 else float("nan")
    comb_dB = _agg_branches([
        _cert_scaled_branch(_sum_accums([A_ret_acc[y][x] for y in range(M) if y != x]), Es_acc[x])
        for x in range(M)
    ]) if M > 0 else float("nan")

    # Maximally-mixed-prior average retrodiction error on comb:
    #   eta_B_bar_comb = max_{z: d_z > 0} Tr(sum_{x!=z} A_ret[x,z]) / Tr(sum_x A_ret[x,z])
    # Uses exponent-normalized accumulation (immune to subnormal wk*||Wxy||_F^2 underflow under
    # degenerate-basis rotation), tropical max-plus exponent propagation for structural zeros
    # and arbitrary multi-factor subnormal underflow across P_z U P_x U v_k, and Higham
    # entrywise |U||P||U||v| forward-error bounds for denominator reliability.
    n_dim_tot = dS * dE
    eps_f64 = float(np.finfo(np.float64).eps)
    gamma_sq = (16.0 * n_dim_tot * eps_f64) ** 2
    mg_sq, eg_sq = math.frexp(gamma_sq)
    coarse_err_ub = gamma_sq * max(1, M) * (dS ** 5) * (dE ** 2) * max(1.0, float(np.sum(w_pos)))
    TROP_ZERO = -1.0e9

    abs_cache_ready = False
    abs_U_mat: np.ndarray | None = None
    abs_proj_list: list[np.ndarray] = []
    abs_UWx3_all: list[list[np.ndarray]] = []
    E_P_list: list[np.ndarray] = []
    E_UWx_all: list[list[np.ndarray]] = []
    exact_signed_perm_and_coord_proj = False

    def _trop_exp_mat(arr: np.ndarray) -> np.ndarray:
        a = np.abs(arr)
        out = np.full(a.shape, TROP_ZERO, dtype=np.float64)
        nz = a > 0.0
        if np.any(nz):
            _, exps = np.frexp(a[nz])
            out[nz] = (exps - 1).astype(np.float64)
        return out

    def _trop_mul(EA: np.ndarray, EB: np.ndarray) -> np.ndarray:
        r, _ = EA.shape
        _, c = EB.shape
        out = np.full((r, c), TROP_ZERO, dtype=np.float64)
        for j in range(c):
            col = EB[:, j]
            nz = np.flatnonzero(col > TROP_ZERO * 0.5)
            if nz.size > 0:
                v = np.max(EA[:, nz] + col[nz][None, :], axis=1)
                v[v < TROP_ZERO * 0.5] = TROP_ZERO
                out[:, j] = v
        return out

    def _is_exact_signed_perm(mat: np.ndarray) -> bool:
        nz = mat != 0
        if np.any(np.sum(nz, axis=1) > 1):
            return False
        vals = mat[nz]
        if vals.size == 0:
            return True
        re_ok = ((vals.real == 1.0) | (vals.real == -1.0)) & (vals.imag == 0.0)
        im_ok = (vals.real == 0.0) & ((vals.imag == 1.0) | (vals.imag == -1.0))
        return bool(np.all(re_ok | im_ok))

    def _is_exact_coord_proj(mat: np.ndarray) -> bool:
        if not _is_exact_diagonal(mat):
            return False
        diag_v = np.diag(mat)
        return bool(np.all((diag_v.imag == 0.0) & ((diag_v.real == 0.0) | (diag_v.real == 1.0))))

    def _ensure_abs_cache() -> None:
        nonlocal abs_cache_ready, abs_U_mat, abs_proj_list, abs_UWx3_all
        nonlocal E_P_list, E_UWx_all, exact_signed_perm_and_coord_proj
        if abs_cache_ready:
            return
        abs_U_mat = np.abs(U_se)
        abs_proj_list = [np.abs(P) for P in proj_S]
        E_U = _trop_exp_mat(U_se)
        E_P_list = [_trop_exp_mat(P) for P in proj_S]
        exact_signed_perm_and_coord_proj = _is_exact_signed_perm(U_se) and all(
            _is_exact_coord_proj(P) for P in proj_S
        )
        abs_UWx3_all = [[None] * n_eig for _ in range(M)]  # type: ignore
        E_UWx_all = [[None] * n_eig for _ in range(M)]  # type: ignore
        for kk in range(n_eig):
            abs_vk = np.abs(V_pos[:, kk])
            E_vk = _trop_exp_mat(V_pos[:, kk])
            abs_emb = np.zeros((n_dim_tot, dS), dtype=np.float64)
            E_emb = np.full((n_dim_tot, dS), TROP_ZERO, dtype=np.float64)
            for a_i in range(dS):
                abs_emb[a_i * dE:(a_i + 1) * dE, a_i] = abs_vk
                E_emb[a_i * dE:(a_i + 1) * dE, a_i] = E_vk
            abs_V1_3 = (abs_U_mat @ abs_emb).reshape(dS, dE, dS)
            E_V1_2 = _trop_mul(E_U, E_emb).reshape(dS, dE * dS)
            for xx in range(M):
                abs_Wx = np.einsum("ij,jeb->ieb", abs_proj_list[xx], abs_V1_3).reshape(n_dim_tot, dS)
                abs_UWx3_all[xx][kk] = (abs_U_mat @ abs_Wx).reshape(dS, dE, dS)
                E_Wx_2 = np.max(E_P_list[xx][:, :, None] + E_V1_2[None, :, :], axis=1)
                E_Wx_2[E_Wx_2 < TROP_ZERO * 0.5] = TROP_ZERO
                E_UWx_all[xx][kk] = _trop_mul(E_U, E_Wx_2.reshape(n_dim_tot, dS)).reshape(dS, dE * dS)
        abs_cache_ready = True

    def _trop_outcome_wxy(z_idx: int, xx_idx: int, kk_idx: int) -> np.ndarray:
        E_w = np.max(E_P_list[z_idx][:, :, None] + E_UWx_all[xx_idx][kk_idx][None, :, :], axis=1)
        E_w[E_w < TROP_ZERO * 0.5] = TROP_ZERO
        return E_w.reshape(n_dim_tot, dS)

    outcome_status: list[str] = ["structural_zero"] * M
    outcome_md: list[float] = [0.0] * M
    outcome_ed: list[int] = [0] * M
    outcome_col_subnormal: list[bool] = [False] * M
    uniform_prior_vals: list[float] = []
    uniform_prior_unresolved = False
    for z in range(M):
        md, ed = _sum_scaled_terms(den_terms_x[z])
        mn_z, en_z = _sum_scaled_terms(num_terms_x[z])
        outcome_md[z] = md
        outcome_ed[z] = ed
        den_approx = _ldexp_scalar(md, ed) if md > 0.0 else 0.0
        if md > 0.0 and den_approx > 1e8 * coarse_err_ub:
            outcome_status[z] = "positive"
            val_z = min(1.0, max(0.0, _ldexp_scalar(mn_z / md, en_z - ed))) if mn_z > 0.0 else 0.0
            uniform_prior_vals.append(val_z)
            continue
        # Slow path (zero or tiny outcome trace): tropical exponent propagation + Higham |U||P||U||v| check
        _ensure_abs_cache()
        err_terms_z: list[tuple[float, int]] = []
        has_nonzero_path_z = False
        for kk in range(n_eig):
            wk = float(w_pos[kk])
            if wk <= 0.0:
                continue
            mw_k, ew_k = math.frexp(wk)
            for xx in range(M):
                E_Wxy = _trop_outcome_wxy(z, xx, kk)
                nz_mask = E_Wxy > TROP_ZERO * 0.5
                if np.any(nz_mask):
                    has_nonzero_path_z = True
                    e_trop_max = int(np.max(E_Wxy))
                    if (not exact_signed_perm_and_coord_proj) and e_trop_max < -1020:
                        err_terms_z.append((mw_k, ew_k + 2 * e_trop_max + 12))
                    if not exact_signed_perm_and_coord_proj:
                        for c_col in range(dS):
                            c_max = float(np.max(E_Wxy[:, c_col]))
                            if TROP_ZERO * 0.5 < c_max < -1020.0:
                                outcome_col_subnormal[z] = True
                abs_Wxy = np.einsum("ij,jeb->ieb", abs_proj_list[z], abs_UWx3_all[xx][kk]).reshape(n_dim_tot, dS)
                ma_e, ea_e = _norm2_scaled(abs_Wxy)
                if ma_e > 0.0:
                    err_terms_z.append((mw_k * ma_e * mg_sq, ew_k + ea_e + eg_sq))
        me, ee = _sum_scaled_terms(err_terms_z)
        if not has_nonzero_path_z and me == 0.0 and md == 0.0:
            # True structural zero outcome (no nonzero path exists at any scale)
            outcome_status[z] = "structural_zero"
            continue
        if md == 0.0 or (me == 0.0 and has_nonzero_path_z) or (me > 0.0 and _ldexp_scalar(md / me, ed - ee) <= 1e8):
            outcome_status[z] = "unresolved"
            uniform_prior_unresolved = True
            uniform_prior_vals.append(float("nan"))
        else:
            outcome_status[z] = "positive"
            val_z = min(1.0, max(0.0, _ldexp_scalar(mn_z / md, en_z - ed))) if mn_z > 0.0 else 0.0
            uniform_prior_vals.append(val_z)
    if not uniform_prior_vals:
        uniform_prior_unresolved = True
        eta_B_bar_comb = float("nan")
    else:
        eta_B_bar_comb = _nan_propagating_max(uniform_prior_vals)

    # Worst-case all-input Bayesian retrodiction error on comb:
    #   eta_B_comb = max_{z: D_z != 0} sup_v <v| sum_{x!=z} A_ret[x,z] |v> / <v| sum_x A_ret[x,z] |v>
    # Algebraically satisfies 0 <= eta_B_bar_comb <= eta_B_comb <= 1 (since 0 <= N_z <= D_z = N_z + A_{zz}).
    # Propagates unresolved outcome status from uniform-prior checks and rank-deficient/ill-conditioned D_z,
    # uses exact algebraic 1.0 / 0.0 when A_{zz} or N_z has zero structural paths, and reconstructs
    # per-column-scaled common-exponent (N_z_s, D_z_s) whenever raw float64 A_ret underflows.
    eta_B_comb_vals: list[float] = []
    for z in range(M):
        if outcome_status[z] == "structural_zero":
            continue
        if outcome_status[z] == "unresolved":
            loewner_statuses.append("indeterminate_comb_outcome")
            eta_B_comb_vals.append(float("nan"))
            continue
        # Exact algebraic shortcuts when A_{zz} == 0 or N_z == 0 structurally
        if not same_terms_x[z]:
            _ensure_abs_cache()
            has_same_path = any(
                bool(np.any(_trop_outcome_wxy(z, z, kk) > TROP_ZERO * 0.5))
                for kk in range(n_eig) if float(w_pos[kk]) > 0.0
            )
            if not has_same_path:
                loewner_statuses.append("numerical_finite")
                eta_B_comb_vals.append(1.0)
                continue
        if not num_terms_x[z]:
            _ensure_abs_cache()
            has_num_path = any(
                bool(np.any(_trop_outcome_wxy(z, xx, kk) > TROP_ZERO * 0.5))
                for kk in range(n_eig) if float(w_pos[kk]) > 0.0
                for xx in range(M) if xx != z
            )
            if not has_num_path:
                loewner_statuses.append("numerical_finite")
                eta_B_comb_vals.append(0.0)
                continue

        N_z = sum((A_ret[x][z] for x in range(M) if x != z), zero_S.copy())
        D_z = sum((A_ret[x][z] for x in range(M)), zero_S.copy())
        tr_Dz = float(np.trace(D_z).real)
        den_approx_z = _ldexp_scalar(outcome_md[z], outcome_ed[z]) if outcome_md[z] > 0.0 else 0.0
        dropped_subspace = outcome_col_subnormal[z]
        if (
            outcome_ed[z] >= -900
            and tr_Dz > 0.0
            and den_approx_z > 0.0
            and abs(tr_Dz - den_approx_z) <= 1e-6 * den_approx_z
        ):
            c_eta = certify_loewner_ratio(N_z, D_z)
        else:
            e_ref = outcome_ed[z]
            N_z_s = np.zeros((dS, dS), dtype=np.complex128)
            D_z_s = np.zeros((dS, dS), dtype=np.complex128)
            for kk in range(n_eig):
                wk = float(w_pos[kk])
                if wk <= 0.0:
                    continue
                mw_k, ew_k = math.frexp(wk)
                for xx in range(M):
                    UWx3_kx = (U_se @ Wx_all[xx][kk]).reshape(dS, dE, dS)
                    Wxy_kz = np.einsum("ij,jeb->ieb", proj_S[z], UWx3_kx).reshape(dS * dE, dS)
                    # Per-column exponent scaling prevents mixed-scale column underflow in Wxy^H Wxy
                    col_ea = [0] * dS
                    col_nz = [False] * dS
                    Wxy_cols: list[np.ndarray | None] = [None] * dS
                    for c_i in range(dS):
                        col_v = Wxy_kz[:, c_i]
                        mc = float(np.max(np.abs(col_v)))
                        if mc > 0.0:
                            _, ec = math.frexp(mc)
                            col_ea[c_i] = ec
                            col_nz[c_i] = True
                            Wxy_cols[c_i] = _ldexp_array(col_v, -ec)
                    for c_i in range(dS):
                        if not col_nz[c_i]:
                            continue
                        for c_j in range(c_i, dS):
                            if not col_nz[c_j]:
                                continue
                            e_term = ew_k + col_ea[c_i] + col_ea[c_j] - e_ref
                            if e_term < -1100:
                                dropped_subspace = True
                                continue
                            ip = complex(np.vdot(Wxy_cols[c_i], Wxy_cols[c_j]))
                            g_ij = _ldexp_scalar(mw_k, e_term) * ip
                            D_z_s[c_i, c_j] += g_ij
                            if c_i != c_j:
                                D_z_s[c_j, c_i] += g_ij.conjugate()
                            if xx != z:
                                N_z_s[c_i, c_j] += g_ij
                                if c_i != c_j:
                                    N_z_s[c_j, c_i] += g_ij.conjugate()
            c_eta = certify_loewner_ratio(herm(N_z_s), herm(D_z_s))

        st_eta = str(c_eta["status"])
        val_eta = float(c_eta["ratio"])
        if st_eta.startswith("indeterminate") or not math.isfinite(val_eta) or val_eta > 1.0 + 1e-6 or (dropped_subspace and st_eta == "ill_conditioned"):
            loewner_statuses.append(st_eta if st_eta.startswith("indeterminate") else "indeterminate_comb_outcome")
            eta_B_comb_vals.append(float("nan"))
        else:
            loewner_statuses.append(st_eta)
            eta_B_comb_vals.append(min(1.0, max(0.0, val_eta)))

    if not eta_B_comb_vals:
        loewner_statuses.append("indeterminate_comb_outcome")
        eta_B_comb = float("nan")
    else:
        eta_B_comb = _nan_propagating_max(eta_B_comb_vals)
    if math.isfinite(eta_B_bar_comb) and math.isfinite(eta_B_comb):
        if eta_B_comb + 1e-12 < eta_B_bar_comb:
            loewner_statuses.append("indeterminate_retrodiction_inconsistency")
            eta_B_comb = float("nan")
        elif eta_B_comb < eta_B_bar_comb:
            eta_B_comb = min(1.0, eta_B_bar_comb)

    # Additive unnormalized joint-consistency errors (operator norm of off-diagonal sum)
    if M > 0:
        fr_off_s, e_fr_off = _sum_accums([A_fr_acc[x][y] for x in range(M) for y in range(M) if y != x]).as_scaled()
        cb_off_s, e_cb_off = _sum_accums([A_ret_acc[x][y] for x in range(M) for y in range(M) if y != x]).as_scaled()
        fresh_joint_eps = _ldexp_scalar(float(np.max(linalg.eigvalsh(fr_off_s))), e_fr_off)
        comb_joint_eps = _ldexp_scalar(float(np.max(linalg.eigvalsh(cb_off_s))), e_cb_off)
        min_eff_eig = min(_ldexp_scalar(float(np.min(linalg.eigvalsh(E_s))), eE) for E_s, eE in Es_scaled_list)
    else:
        fresh_joint_eps = 0.0
        comb_joint_eps = 0.0
        min_eff_eig = float("nan")
    has_indet = any(st.startswith("indeterminate") for st in loewner_statuses)

    return {
        "fresh_delta_F": float(fresh_dF),
        "fresh_delta_B": float(fresh_dB),
        "comb_delta_F": float(comb_dF),
        "comb_delta_B": float(comb_dB),
        "comb_eta_B_worst": float(eta_B_comb),
        "comb_eta_B_uniform_prior": float(eta_B_bar_comb),
        "uniform_prior_unresolved": uniform_prior_unresolved,
        "fresh_joint_eps": float(max(0.0, fresh_joint_eps)),
        "comb_joint_eps": float(max(0.0, comb_joint_eps)),
        "min_effect_eig": float(min_eff_eig),
        "bath_rank_unresolved": bath_rank_unresolved,
        "has_indeterminate_loewner": has_indet,
        "loewner_statuses": loewner_statuses,
        "Es": Es,
        "A_fr": A_fr,
        "A_ret": A_ret,
    }


def eval_floor_rigidity_sweep(
    U_half: np.ndarray,
    rho_E: np.ndarray,
    dS: int,
    dE: int,
    proj_S: list[np.ndarray],
    p_targets: tuple[float, ...] = (0.50, 0.25, 0.10, 0.05),
    bath_ensemble: tuple[np.ndarray, np.ndarray] | None = None,
) -> list[dict[str, Any]]:
    """
    Non-trivial floor-protected rigidity sweep (Theorem 2(e)) on the physical
    symmetric evolve-project-evolve (EPE) open-system instrument:
      I_x^{EPE}(rho) = Tr_E[ U(t/2) (P_x x I_E) U(t/2) (rho x rho_E) U(t/2)^H (P_x x I_E) U(t/2)^H ].
    Primary input states are fermion-parity-superselection-consistent, basis/phase-invariant
    block-diagonal states rho_SS(p) = c * (P_0 / Tr P_0) + (1 - c) * (P_1 / Tr P_1) with
    [P_x, rho_SS] = 0 identically (zero even-odd parity coherence, cross-platform deterministic).
    Every tau-optimized bound is compared against the LHS computed at the SAME tau_opt.
    """
    if bath_ensemble is not None:
        w_pos, V_pos = bath_ensemble
        w_pos = np.asarray(w_pos, dtype=np.float64)
        V_pos = np.asarray(V_pos, dtype=np.complex128)
    else:
        H_rho = herm(rho_E)
        if _is_exact_diagonal(H_rho):
            w_diag = np.diag(H_rho).real.astype(np.float64)
            pos = w_diag > 0.0
            w_pos = w_diag[pos]
            V_pos = np.eye(dE, dtype=np.complex128)[:, pos]
        else:
            wE, VE = linalg.eigh(H_rho)
            pos = wE > 0.0
            w_pos, V_pos = wE[pos], VE[:, pos]
    raw_k0: list[tuple[float, np.ndarray]] = []
    raw_k1: list[tuple[float, np.ndarray]] = []
    E0_acc = _ScaledHermAccum(dS)
    E1_acc = _ScaledHermAccum(dS)
    for k in range(len(w_pos)):
        wk = float(w_pos[k])
        if wk <= 0.0:
            continue
        vk = V_pos[:, k]
        embed = np.zeros((dS * dE, dS), dtype=np.complex128)
        for a in range(dS):
            embed[a * dE:(a + 1) * dE, a] = vk
        V1_3 = (U_half @ embed).reshape(dS, dE, dS)
        for x_idx, raw_kl, E_acc in ((0, raw_k0, E0_acc), (1, raw_k1, E1_acc)):
            Wx = np.einsum("ij,jeb->ieb", proj_S[x_idx], V1_3).reshape(dS * dE, dS)
            V2_3 = (U_half @ Wx).reshape(dS, dE, dS)
            for e_idx in range(dE):
                V_e = V2_3[:, e_idx, :]
                if float(np.max(np.abs(V_e))) <= 0.0:
                    continue
                raw_kl.append((wk, V_e))
                E_acc.add_gram(wk, V_e)

    E0_s, e_E0 = E0_acc.as_scaled()
    E1_s, e_E1 = E1_acc.as_scaled()
    E0 = E0_acc.to_float64()

    def _scaled_cp_dual_acc(raw_kl: list[tuple[float, np.ndarray]], op_s: np.ndarray, e_op: int) -> _ScaledHermAccum:
        acc = _ScaledHermAccum(dS)
        for wk_i, V_e in raw_kl:
            max_v = float(np.max(np.abs(V_e)))
            if wk_i <= 0.0 or max_v <= 0.0:
                continue
            mw_i, ew_i = math.frexp(wk_i)
            if 2.0 ** (-100) <= max_v <= 2.0 ** 100:
                ea_v = 0
                V_s = V_e
            else:
                _, ea_v = math.frexp(max_v)
                V_s = _ldexp_array(V_e, -ea_v)
            acc.add_scaled((2.0 * mw_i) * (V_s.conj().T @ op_s @ V_s), (ew_i - 1) + 2 * ea_v + e_op)
        return acc

    def _scaled_cp_apply_acc(raw_kl: list[tuple[float, np.ndarray]], rho: np.ndarray) -> _ScaledHermAccum:
        acc = _ScaledHermAccum(dS)
        for wk_i, V_e in raw_kl:
            max_v = float(np.max(np.abs(V_e)))
            if wk_i <= 0.0 or max_v <= 0.0:
                continue
            mw_i, ew_i = math.frexp(wk_i)
            if 2.0 ** (-100) <= max_v <= 2.0 ** 100:
                ea_v = 0
                V_s = V_e
            else:
                _, ea_v = math.frexp(max_v)
                V_s = _ldexp_array(V_e, -ea_v)
            acc.add_scaled((2.0 * mw_i) * (V_s @ rho @ V_s.conj().T), (ew_i - 1) + 2 * ea_v)
        return acc

    A01_s, e_A01 = _scaled_cp_dual_acc(raw_k0, E1_s, e_E1).as_scaled()
    A10_s, e_A10 = _scaled_cp_dual_acc(raw_k1, E0_s, e_E0).as_scaled()
    e_a01_val = max(0.0, float(np.max(linalg.eigvalsh(A01_s))))
    e_a10_val = max(0.0, float(np.max(linalg.eigvalsh(A10_s))))
    eps_01 = _ldexp_scalar(e_a01_val, e_A01)
    eps_10 = _ldexp_scalar(e_a10_val, e_A10)
    eps_F_add = max(0.0, eps_01, eps_10)
    eps_B_add = eps_F_add
    # Preserve exact (mantissa, exp) of eps_F_add for underflow-free division by tv * p_fl
    cand_eps: list[tuple[float, int]] = []
    if e_a01_val > 0.0:
        m01, e01 = math.frexp(e_a01_val)
        cand_eps.append((m01, e01 + e_A01))
    if e_a10_val > 0.0:
        m10, e10 = math.frexp(e_a10_val)
        cand_eps.append((m10, e10 + e_A10))
    if cand_eps:
        eps_m, eps_e = max(cand_eps, key=lambda t: (t[1], t[0]))
    else:
        eps_m, eps_e = 0.0, 0
    P_ind = spectral_indicator(E0, 0.5)
    lam_min = _ldexp_scalar(float(np.min(linalg.eigvalsh(E0_s))), e_E0)

    P0_s, P1_s = proj_S[0], proj_S[1]
    rho_sec0 = P0_s / float(np.trace(P0_s).real)
    rho_sec1 = P1_s / float(np.trace(P1_s).real)
    e_sec0 = _ldexp_scalar(float(np.trace(E0_s @ rho_sec0).real), e_E0)
    e_sec1 = _ldexp_scalar(float(np.trace(E0_s @ rho_sec1).real), e_E0)

    def eval_rho(rho: np.ndarray, p_floor_lbl: float, state_kind: str) -> dict[str, Any]:
        # Verify zero even-odd parity coherence on parity-superselection-consistent inputs
        off_coh = float(np.linalg.norm(P0_s @ rho @ P1_s))
        assert off_coh < 1e-14, f"Unexpected parity coherence {off_coh} in {state_kind}"
        sig0_acc = _scaled_cp_apply_acc(raw_k0, rho)
        sig1_acc = _scaled_cp_apply_acc(raw_k1, rho)
        sig0_s, e_sig0 = sig0_acc.as_scaled()
        sig0 = sig0_acc.to_float64()
        sig1 = sig1_acc.to_float64()
        phi_tot = sig0 + sig1
        comp0 = P_ind @ phi_tot @ P_ind
        tr_s0 = float(np.trace(sig0_s).real)
        p0 = _ldexp_scalar(tr_s0, e_sig0) if tr_s0 > 0.0 else 0.0
        q0 = float(np.trace(comp0).real)
        actual = trace_norm(sig0_s / tr_s0 - comp0 / q0) if (tr_s0 > 0.0 and q0 > 0.0) else float("nan")
        # Underflow-free (mantissa, exp) for p_fl = min(p_floor_lbl, p0) and ratio eps / p_fl
        if tr_s0 > 0.0 and p_floor_lbl > 0.0:
            mp0, ep0 = math.frexp(tr_s0)
            ep0 += e_sig0
            mlbl, elbl = math.frexp(float(p_floor_lbl))
            if (elbl, mlbl) < (ep0, mp0):
                mp_fl, ep_fl = mlbl, elbl
            else:
                mp_fl, ep_fl = mp0, ep0
            p_fl = _ldexp_scalar(mp_fl, ep_fl)
            ratio_eps_p = _ldexp_scalar(eps_m / mp_fl, eps_e - ep_fl) if eps_m > 0.0 else 0.0
            a_half = ratio_eps_p / 0.5
            b_half = a_half
            bound_half = 2.0 * math.sqrt(a_half) + b_half + max(a_half, b_half)
        else:
            p_fl = 0.0
            ratio_eps_p = float("inf")
            bound_half = float("inf")

        taus = np.linspace(0.05, 0.95, 37)
        tau_opt = 0.5
        bound_opt = float("inf")
        if math.isfinite(ratio_eps_p):
            for tv in taus:
                a_tv = ratio_eps_p / (1.0 - float(tv))
                b_tv = ratio_eps_p / float(tv)
                val_tv = 2.0 * math.sqrt(a_tv) + b_tv + max(a_tv, b_tv)
                if val_tv < bound_opt:
                    bound_opt = float(val_tv)
                    tau_opt = float(tv)
        P_ind_opt = spectral_indicator(E0, tau_opt)
        comp0_opt = P_ind_opt @ phi_tot @ P_ind_opt
        q0_opt = float(np.trace(comp0_opt).real)
        actual_opt = trace_norm(sig0_s / tr_s0 - comp0_opt / q0_opt) if (tr_s0 > 0.0 and q0_opt > 0.0) else float("nan")
        same_proj_opt = float(np.linalg.norm(P_ind_opt - P_ind)) < 1e-12
        if math.isfinite(actual):
            assert actual <= bound_half + 1e-10, f"Floor bound violated: actual={actual} > bound={bound_half}"
        if math.isfinite(actual_opt):
            assert actual_opt <= bound_opt + 1e-10, f"Opt floor bound violated: actual_opt={actual_opt} > bound_opt={bound_opt}"
        return {
            "state_kind": state_kind,
            "p_min": float(p_fl),
            "p0_actual": p0,
            "q0_actual": q0,
            "min_effect_eig": lam_min,
            "eps_F_add": eps_F_add,
            "actual_trace_dist": actual,
            "actual_trace_dist_tau_opt": actual_opt,
            "tau_opt": tau_opt,
            "same_proj_as_half": same_proj_opt,
            "bound_tau_half": bound_half,
            "bound_tau_opt": bound_opt,
            "bound_nontrivial_half": bool(bound_half < 2.0),
            "tightness_ratio_half": float(bound_half / actual) if (math.isfinite(actual) and actual > 1e-15) else None,
            "tightness_ratio_opt": float(bound_opt / actual_opt) if (math.isfinite(actual_opt) and actual_opt > 1e-15) else None,
        }

    rows: list[dict[str, Any]] = []
    for pt in p_targets:
        if (e_sec1 < pt < e_sec0) or (e_sec0 < pt < e_sec1):
            c_w = (pt - e_sec1) / (e_sec0 - e_sec1)
            rho_ss = herm(c_w * rho_sec0 + (1.0 - c_w) * rho_sec1)
            rows.append(eval_rho(rho_ss, pt, "parity_ss"))
    rows.append(eval_rho(np.eye(dS, dtype=np.complex128) / float(dS), 0.45, "max_mixed"))
    return rows


# =============================================================================
# MODULE S1: Ward-EOM Identity, BMN Fermion Gap Dichotomy, Tachyon & Virial-Ward
# =============================================================================

def build_quadratic_bfg_operators(
    A_list: list[np.ndarray],
    r: float,
    g: float = 1.0,
    mu: float = 0.0,
) -> dict[str, Any]:
    """
    Exact off-diagonal bosonic kinetic metric K_c, Gauss-eliminated potential V_c^tot,
    Background-Field-Gauge potential V_c^BFG, EOM residual E_EOM, and fermion mass
    operator M_F for an N_BH x N_BH background (A^2, ..., A^D) separated by r along X^1.
    Supports both massless BFSS (mu = 0) and BMN (mu > 0, D = 9 with SO(3)={1,2,3}
    or SO(6) separation axis handled explicitly in BMN audit).
    Here X^1 is the separation axis (transverse indices a = 0..D-2 correspond to X^2..X^D).
    """
    n_trans = len(A_list)
    D = n_trans + 1
    N = A_list[0].shape[0]
    I_N = np.eye(N, dtype=np.complex128)
    dim = n_trans * N

    # Eliminating Pi_W^1 = +(1/r) sum_a A^a Pi_W^a in the gauge W^1 = 0 yields
    # kinetic metric K_c = I + L^H L with L = (1/r)[A^2, ..., A^D], so normal-mode
    # squared frequencies are eigenvalues of K_c^{1/2} V_c^{tot} K_c^{1/2} ~ K_c V_c^{tot}.
    # Expanding V_YM = -(g^2/4) sum_{I,J} Tr([X^I, X^J]^2) around X^1=diag(0,r),
    # X^a=diag(A^a,0), W^1=0 gives:
    #   (V_c^{BFG})_{ab} = g^2 delta_{ab}(r^2 I + sum_c (A^c)^2) + 2 g^2 [A^a, A^b],
    #   (V_c^{tot})_{ab} = (V_c^{BFG})_{ab} - g^2 A^a A^b,
    # satisfying K_c V_c^{tot} = V_c^{BFG} + (1/r^2) A^dag E_op identically.
    L = np.hstack([A / r for A in A_list])  # N x dim
    K_c = np.eye(dim, dtype=np.complex128) + L.conj().T @ L

    sum_A2 = sum((A @ A for A in A_list), np.zeros((N, N), dtype=np.complex128))
    V_tot = np.zeros((dim, dim), dtype=np.complex128)
    V_bfg = np.zeros((dim, dim), dtype=np.complex128)
    E_eom_list: list[np.ndarray] = []

    for a in range(n_trans):
        Aa = A_list[a]
        # Massless YM EOM: E_a^YM = +g^2 sum_c [A^c, [A^c, A^a]]
        Ea = np.zeros((N, N), dtype=np.complex128)
        for c in range(n_trans):
            Ac = A_list[c]
            Ea += (g ** 2) * (Ac @ (Ac @ Aa - Aa @ Ac) - (Ac @ Aa - Aa @ Ac) @ Ac)
        E_eom_list.append(Ea)
        for b in range(n_trans):
            Ab = A_list[b]
            blk_bfg = 2.0 * (g ** 2) * (Aa @ Ab - Ab @ Aa)
            if a == b:
                blk_bfg = blk_bfg + (g ** 2) * ((r ** 2) * I_N + sum_A2)
            blk_tot = blk_bfg - (g ** 2) * (Aa @ Ab)
            V_bfg[a * N:(a + 1) * N, b * N:(b + 1) * N] = blk_bfg
            V_tot[a * N:(a + 1) * N, b * N:(b + 1) * N] = blk_tot

    # BMN mass + Myers cubic contributions (D=9 with SO(6) separation along X^9):
    #   V_BMN = V_YM + (1/2)(mu/3)^2 sum_{i=0}^2 Tr((X^i)^2)
    #           + (1/2)(mu/6)^2 sum_{m=3}^8 Tr((X^m)^2)
    #           + (i g mu / 3) eps_{ijk} Tr(X^i X^j X^k).
    # For transverse fluctuations at W^9 = 0, the probe residual E_9^{probe} = (mu/6)^2 r
    # drops out of V_c^{tot} and the transverse BMN EOM receives +m_b^2 A^b + i g mu eps_{bcj} A^c A^j,
    # preserving K_c V_c^{tot} = V_c^{BFG} + r^{-2} A^dag E_op identically.
    if abs(mu) > 0.0:
        assert n_trans == 8, "BMN SO(6)-axis separation requires D=9 (8 transverse matrices)"
        eps3 = [
            (0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
            (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0),
        ]
        for a in range(n_trans):
            m_a = (mu / 3.0) if a < 3 else (mu / 6.0)
            V_tot[a * N:(a + 1) * N, a * N:(a + 1) * N] += (m_a ** 2) * I_N
            V_bfg[a * N:(a + 1) * N, a * N:(a + 1) * N] += (m_a ** 2) * I_N
            E_eom_list[a] = E_eom_list[a] + (m_a ** 2) * A_list[a]
        for a, j_idx, b, sgn in eps3:
            term = 1j * g * mu * sgn * A_list[j_idx]
            V_tot[a * N:(a + 1) * N, b * N:(b + 1) * N] += term
            V_bfg[a * N:(a + 1) * N, b * N:(b + 1) * N] += term
        for a in range(3):
            for j_idx in range(3):
                for k_idx in range(3):
                    for (x, y, z, sgn) in eps3:
                        if (x, y, z) == (a, j_idx, k_idx):
                            E_eom_list[a] = E_eom_list[a] + 1j * g * mu * sgn * (A_list[j_idx] @ A_list[k_idx])

    # Assemble E_EOM operator: (E_op)_{ab} = (1/r^2) A^a E_b
    E_op = np.zeros((dim, dim), dtype=np.complex128)
    for a in range(n_trans):
        for b in range(n_trans):
            E_op[a * N:(a + 1) * N, b * N:(b + 1) * N] = (1.0 / (r ** 2)) * (A_list[a] @ E_eom_list[b])

    ward_err = float(np.linalg.norm(K_c @ V_tot - V_bfg - E_op))
    assert ward_err < 1e-11, f"Ward-EOM identity failed: {ward_err}"

    return {
        "K_c": herm(K_c),
        "V_tot": herm(V_tot),
        "V_bfg": herm(V_bfg),
        "E_op": E_op,
        "E_eom_list": E_eom_list,
        "ward_err": ward_err,
    }


def fd_hessian_audit(A_list: list[np.ndarray], r: float, g: float = 1.0, mu: float = 0.0) -> dict[str, float]:
    """
    Full Hermitian Hessian extraction from the exact matrix potential V(X) around
    X_sep = diag(0, r), X^a = diag(A^a, 0), W_sep = 0 using polarization identities
    and two-step Richardson extrapolation (cancelling the quartic O(h^2) term exactly
    because V(W) is strictly degree 4 in W). Audits the complete matrix V_tot as well
    as the Ward-EOM identity directly on the extracted Hessian V_FD.
    """
    n_trans = len(A_list)
    N = A_list[0].shape[0]
    dim = n_trans * N
    eps3 = [
        (0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
        (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0),
    ]

    def pot(W_vec: np.ndarray) -> float:
        X_sep = np.zeros((N + 1, N + 1), dtype=np.complex128)
        X_sep[N, N] = r
        Xs = [X_sep]
        for a in range(n_trans):
            Xa = np.zeros((N + 1, N + 1), dtype=np.complex128)
            Xa[:N, :N] = A_list[a]
            wa = W_vec[a * N:(a + 1) * N]
            Xa[:N, N] = wa
            Xa[N, :N] = wa.conj()
            Xs.append(Xa)
        val = 0.0
        n_all = len(Xs)
        for I in range(n_all):
            for J in range(I + 1, n_all):
                C = Xs[I] @ Xs[J] - Xs[J] @ Xs[I]
                val += -0.5 * (g ** 2) * float(np.trace(C @ C).real)
        if abs(mu) > 0.0:
            # Separation axis Xs[0] is X^9 in SO(6) with mass mu/6 (probe residual E_9 = (mu/6)^2 r)
            val += 0.5 * ((mu / 6.0) ** 2) * float(np.trace(Xs[0] @ Xs[0]).real)
            for a in range(n_trans):
                m_a = (mu / 3.0) if a < 3 else (mu / 6.0)
                val += 0.5 * (m_a ** 2) * float(np.trace(Xs[a + 1] @ Xs[a + 1]).real)
            for a, b, c, sgn in eps3:
                val += (1j * g * mu * sgn / 3.0 * np.trace(Xs[a + 1] @ Xs[b + 1] @ Xs[c + 1])).real
        return float(val)

    v0 = pot(np.zeros(dim, dtype=np.complex128))
    # Because V(W) is a polynomial of degree <= 4 in W (odd terms cancel identically in V(+h u)+V(-h u)),
    # Richardson extrapolation with O(1) steps h1=0.5, h2=0.25 eliminates the quartic term algebraically
    # without small-h floating-point cancellation.
    h1, h2 = 0.5, 0.25

    def quad_richardson(u: np.ndarray) -> float:
        q1 = (pot(h1 * u) + pot(-h1 * u) - 2.0 * v0) / (2.0 * h1 * h1)
        q2 = (pot(h2 * u) + pot(-h2 * u) - 2.0 * v0) / (2.0 * h2 * h2)
        return (4.0 * q2 - q1) / 3.0

    V_fd = np.zeros((dim, dim), dtype=np.complex128)
    basis = np.eye(dim, dtype=np.complex128)
    for i in range(dim):
        V_fd[i, i] = quad_richardson(basis[i])
    for i in range(dim):
        for j in range(i + 1, dim):
            re_ij = 0.25 * (quad_richardson(basis[i] + basis[j]) - quad_richardson(basis[i] - basis[j]))
            im_ij = 0.25 * (quad_richardson(basis[i] - 1j * basis[j]) - quad_richardson(basis[i] + 1j * basis[j]))
            V_fd[i, j] = re_ij + 1j * im_ij
            V_fd[j, i] = re_ij - 1j * im_ij

    ops = build_quadratic_bfg_operators(A_list, r, g=g, mu=mu)
    V_tot = ops["V_tot"]
    hess_rel_err = float(np.linalg.norm(V_fd - V_tot) / max(1.0, np.linalg.norm(V_tot)))
    ward_fd_err = float(np.linalg.norm(ops["K_c"] @ V_fd - ops["V_bfg"] - ops["E_op"]))
    return {
        "dim": dim,
        "full_hessian_rel_err": hess_rel_err,
        "ward_identity_on_fd_err": ward_fd_err,
    }


def audit_s1_ward_bmn_tachyon() -> dict[str, Any]:
    print("[S1] Ward-EOM identity, BMN gap dichotomy, Sylvester tachyon & Virial-Ward...")
    g = 1.0
    res: dict[str, Any] = {}

    # 1. BPS K_c V_c zero-point cancellation across D in {2, 3, 5, 9}
    bps_checks = {}
    for D in (2, 3, 5, 9):
        gammas = build_gamma_matrices(D)
        n_F = gammas[0].shape[0]
        # Commuting N_BH = 2 traceless BPS background along X^2: A^2 = diag(+1.2, -1.2), others 0
        R_bg = 1.2
        r_test = 3.5
        A_comm = [np.diag([R_bg, -R_bg]).astype(np.complex128)] + [
            np.zeros((2, 2), dtype=np.complex128) for _ in range(D - 2)
        ]
        ops = build_quadratic_bfg_operators(A_comm, r_test, g=g, mu=0.0)
        assert ops["ward_err"] < 1e-12
        # Normal-mode bosonic frequencies from K_c V_c (each complex W^a = 2 real oscillators -> E_0^(B) = sum sqrt(eig(K_c V_c)))
        K_half = linalg.sqrtm(ops["K_c"])
        kv_eigs = linalg.eigvalsh(herm(K_half @ ops["V_tot"] @ K_half))
        bos_zp = float(np.sum(np.sqrt(np.maximum(0.0, kv_eigs))))
        # Unrenormalized (no-K_c) bosonic zero-point energy
        noK_eigs = linalg.eigvalsh(ops["V_tot"])
        bos_zp_noK = float(np.sum(np.sqrt(np.maximum(0.0, noK_eigs))))
        # Fermionic zero-point energy: M_F = g (r gamma^1 x I_N - sum_a gamma^{a+1} x A^a)
        # Complex off-diagonal fermion psi has n_F * N components -> E_0^(F) = -(1/2) sum |eig(M_F)|
        # Check supersymmetric pairing: n_F = 2*(D-1) for D=2 (2=2), D=3 (4=4), D=5 (8=8), D=9 (16=16)!
        M_F = g * np.kron(gammas[0], r_test * np.eye(2, dtype=np.complex128))
        for a, Aa in enumerate(A_comm):
            M_F = M_F - g * np.kron(gammas[a + 1], Aa)
        ferm_zp = -0.5 * float(np.sum(np.abs(linalg.eigvalsh(herm(M_F)))))
        net_zp = bos_zp + ferm_zp
        fake_noK = bos_zp_noK + ferm_zp
        assert abs(net_zp) < 1e-12, f"BPS ZP cancellation failed at D={D}: {net_zp}"
        assert fake_noK < -1e-2, f"Expected fake no-K_c attraction at D={D}: {fake_noK}"
        bps_checks[f"D{D}"] = {
            "D": D,
            "n_F": n_F,
            "bos_zp_with_Kc": bos_zp,
            "bos_zp_without_Kc": bos_zp_noK,
            "ferm_zp": ferm_zp,
            "net_zp_with_Kc": abs(net_zp),
            "fake_attraction_without_Kc": fake_noK,
        }
    res["bps_zero_point"] = bps_checks

    # 2. Full polarization-extracted Hessian audit on D=3 YM, random off-shell D=4 YM (N=2),
    #    D=9 BMN 1/2-BPS fuzzy sphere, and random off-shell D=9 BMN (testing mass + Myers + probe E_9)
    J1, J2, J3 = build_su2_generators(1.0)
    fd_ym_res = fd_hessian_audit([0.8 * J1, 0.6 * J2], r=4.0, g=g, mu=0.0)
    rng_s1 = np.random.default_rng(SEED + 101)
    A_rand_ym = [herm(rng_s1.normal(size=(2, 2)) + 1j * rng_s1.normal(size=(2, 2))) for _ in range(3)]
    fd_rand_ym = fd_hessian_audit(A_rand_ym, r=2.7, g=1.3, mu=0.0)
    mu_bmn = 3.0
    scale_bps = mu_bmn / (3.0 * g)
    A_bmn_bps = [scale_bps * J1, scale_bps * J2, scale_bps * J3] + [
        np.zeros((3, 3), dtype=np.complex128) for _ in range(5)
    ]
    fd_bmn_res = fd_hessian_audit(A_bmn_bps, r=4.0, g=g, mu=mu_bmn)
    A_rand_bmn = [herm(rng_s1.normal(size=(2, 2)) + 1j * rng_s1.normal(size=(2, 2))) for _ in range(8)]
    fd_rand_bmn = fd_hessian_audit(A_rand_bmn, r=3.1, g=1.2, mu=2.4)
    assert fd_ym_res["full_hessian_rel_err"] < 1e-11 and fd_ym_res["ward_identity_on_fd_err"] < 1e-10
    assert fd_rand_ym["full_hessian_rel_err"] < 1e-11 and fd_rand_ym["ward_identity_on_fd_err"] < 1e-10
    assert fd_bmn_res["full_hessian_rel_err"] < 1e-11 and fd_bmn_res["ward_identity_on_fd_err"] < 1e-10
    assert fd_rand_bmn["full_hessian_rel_err"] < 1e-11 and fd_rand_bmn["ward_identity_on_fd_err"] < 1e-10
    res["fd_hessian_audit"] = {
        "ym_d3_j1": fd_ym_res,
        "ym_d4_n2_random_offshell": fd_rand_ym,
        "bmn_d9_j1_bps": fd_bmn_res,
        "bmn_d9_n2_random_offshell": fd_rand_bmn,
    }

    # 3. D=9 BFSS off-shell O(1/r^3) anomaly vs. BMN 1/2-BPS restoration & commuting-yet-anomalous control
    g9 = build_gamma_matrices(9)
    # BMN fermion mass matrix along SO(6) axis X^9 (gamma^9 = g9[8], SO(3) = g9[0,1,2], i*gamma^{123} = i*g9[0]@g9[1]@g9[2]):
    # Note: in build_quadratic_bfg_operators, separation axis is g9[8] and transverse a=0..7 are g9[0..7]!
    gamma123 = g9[0] @ g9[1] @ g9[2]
    i_g123 = 1j * gamma123
    assert np.linalg.norm(i_g123 - i_g123.conj().T) < 1e-13
    assert np.linalg.norm(i_g123 @ i_g123 - np.eye(16)) < 1e-13
    # Anticommutation with SO(6) axis g9[8] vs commutation with SO(3) axis g9[0]:
    so6_anticomm_err = float(np.linalg.norm(g9[8] @ i_g123 + i_g123 @ g9[8]))
    so3_comm_err = float(np.linalg.norm(g9[0] @ i_g123 - i_g123 @ g9[0]))
    assert so6_anticomm_err < 1e-13
    assert so3_comm_err < 1e-13

    def compute_d9_zp_diff(A_list: list[np.ndarray], r_val: float, mu_val: float) -> dict[str, float]:
        ops = build_quadratic_bfg_operators(A_list, r_val, g=g, mu=mu_val)
        K_half = linalg.sqrtm(ops["K_c"])
        kv_eigs = linalg.eigvalsh(herm(K_half @ ops["V_tot"] @ K_half))
        bfg_eigs = linalg.eigvalsh(ops["V_bfg"])
        bos_kv = float(np.sum(np.sqrt(np.maximum(0.0, kv_eigs))))
        bos_bfg = float(np.sum(np.sqrt(np.maximum(0.0, bfg_eigs))))
        # Fermionic mass operator M_F for separation along SO(6) axis g9[8]:
        N_loc = A_list[0].shape[0]
        I_N = np.eye(N_loc, dtype=np.complex128)
        M_F = g * np.kron(g9[8], r_val * I_N)
        for a, Aa in enumerate(A_list):
            M_F = M_F - g * np.kron(g9[a], Aa)
        if abs(mu_val) > 0.0:
            # Exact BMN fermion mass term derived directly from Eq. (1) + Eq. (3)
            # (-i mu / 8) Tr(Psi^T gamma^{123} Psi) -> +(mu / 4) (i gamma^{123}) x I_N in M_F!
            M_F_use = M_F + (mu_val / 4.0) * np.kron(i_g123, I_N)
        else:
            M_F_use = M_F
        ferm_zp = -0.5 * float(np.sum(np.abs(linalg.eigvalsh(herm(M_F_use)))))
        comm_KV = float(np.linalg.norm(ops["K_c"] @ ops["V_tot"] - ops["V_tot"] @ ops["K_c"]))
        eom_norm = float(np.linalg.norm(ops["E_op"]))
        return {
            "r": r_val,
            "bos_kv": bos_kv,
            "bos_bfg": bos_bfg,
            "ferm_zp": ferm_zp,
            "E0_kv": bos_kv + ferm_zp,
            "E0_bfg": bos_bfg + ferm_zp,
            "delta_kv_minus_bfg": bos_kv - bos_bfg,
            "ward_err": ops["ward_err"],
            "eom_norm": eom_norm,
            "comm_KV_norm": comm_KV,
            "min_kv_eig": float(np.min(kv_eigs)),
            "min_bfg_eig": float(np.min(bfg_eigs)),
        }

    # Exact r -> 0 1/2-BPS BMN zero-point cancellation check (J^i (+) 0 is exact 1/2-BPS vacuum!)
    # Use r = 0.05 so K_c = I + (1/r^2) A^dag A has condition O(1e3) and Ward err < 1e-12,
    # AND independently verify exact r = 0.0 V_bfg + M_F_use cancellation (8 transverse + 1 longitudinal X^9 mode)!
    bmn_r0_check = compute_d9_zp_diff(A_bmn_bps, r_val=0.05, mu_val=mu_bmn)
    assert abs(bmn_r0_check["delta_kv_minus_bfg"]) < 1e-9, (
        f"BMN r->0 Ward restoration failed: {bmn_r0_check['delta_kv_minus_bfg']}"
    )
    # Direct r = 0 exact 1/2-BPS spectrum check: 9 bosonic modes minus 1 BFG Faddeev-Popov ghost
    # (V_ghost = g^2 sum (A^a)^2) cancels ferm_zp identically!
    ops_r0 = build_quadratic_bfg_operators(A_bmn_bps, 1.0, g=g, mu=mu_bmn)  # subtract r^2=1 to get exact r=0 V_bfg
    V_bfg_r0 = herm(ops_r0["V_bfg"] - (g ** 2) * np.eye(ops_r0["V_bfg"].shape[0], dtype=np.complex128))
    bos_bfg_r0_8trans = float(np.sum(np.sqrt(np.maximum(0.0, linalg.eigvalsh(V_bfg_r0)))))
    sum_A2_bps = sum((A @ A for A in A_bmn_bps), np.zeros((3, 3), dtype=np.complex128))
    V_x9_r0 = herm((g ** 2) * sum_A2_bps + ((mu_bmn / 6.0) ** 2) * np.eye(3, dtype=np.complex128))
    bos_x9_r0 = float(np.sum(np.sqrt(np.maximum(0.0, linalg.eigvalsh(V_x9_r0)))))
    V_ghost_r0 = herm((g ** 2) * sum_A2_bps)
    bos_ghost_r0 = float(np.sum(np.sqrt(np.maximum(0.0, linalg.eigvalsh(V_ghost_r0)))))
    M_F_r0 = (
        -g * sum(np.kron(g9[a], A_bmn_bps[a]) for a in range(len(A_bmn_bps)))
        + (mu_bmn / 4.0) * np.kron(i_g123, np.eye(3, dtype=np.complex128))
    )
    ferm_zp_r0 = -0.5 * float(np.sum(np.abs(linalg.eigvalsh(herm(M_F_r0)))))
    bmn_r0_exact_err = abs(bos_bfg_r0_8trans + bos_x9_r0 - bos_ghost_r0 + ferm_zp_r0)
    assert bmn_r0_exact_err < 1e-12, f"BMN exact r=0 1/2-BPS cancellation failed: {bmn_r0_exact_err}"
    # Also verify opposite-sign fermion mass -(mu/4) i gamma^{123} FAILS 1/2-BPS cancellation by +12!
    M_F_r0_wrong = (
        -g * sum(np.kron(g9[a], A_bmn_bps[a]) for a in range(len(A_bmn_bps)))
        - (mu_bmn / 4.0) * np.kron(i_g123, np.eye(3, dtype=np.complex128))
    )
    ferm_zp_r0_wrong = -0.5 * float(np.sum(np.abs(linalg.eigvalsh(herm(M_F_r0_wrong)))))
    assert abs(bos_bfg_r0_8trans + bos_x9_r0 - bos_ghost_r0 + ferm_zp_r0_wrong) > 10.0, "Wrong-sign BMN mass must break 1/2-BPS!"

    # Off-shell BFSS fuzzy sphere (mu = 0, A^i = J^i) vs. On-shell BMN 1/2-BPS fuzzy sphere (mu = 3, A^i = J^i)
    r_grid_s1 = [3.0, 5.0, 8.0, 12.0, 20.0, 35.0]
    bfss_offshell_scan = []
    bmn_onshell_scan = []
    for rv in r_grid_s1:
        bfss_offshell_scan.append(compute_d9_zp_diff(A_bmn_bps, rv, mu_val=0.0))
        bmn_onshell_scan.append(compute_d9_zp_diff(A_bmn_bps, rv, mu_val=mu_bmn))

    # Verify BFSS off-shell anomaly scales as O(1/r^3) while BMN 1/2-BPS on-shell Ward anomaly is identically 0!
    r_arr = np.array([x["r"] for x in bfss_offshell_scan[-4:]])
    d_arr = np.array([abs(x["delta_kv_minus_bfg"]) for x in bfss_offshell_scan[-4:]])
    bfss_slope = float(np.polyfit(np.log(r_arr), np.log(d_arr), 1)[0])
    assert -3.15 < bfss_slope < -2.85, f"Expected O(1/r^3) BFSS off-shell anomaly, got slope {bfss_slope}"
    assert max(abs(x["delta_kv_minus_bfg"]) for x in bmn_onshell_scan) < 1e-11, "BMN 1/2-BPS Ward anomaly must vanish!"
    assert max(x["eom_norm"] for x in bmn_onshell_scan) < 1e-12, "BMN 1/2-BPS EOM must vanish!"

    # Also verify BMN unstable non-BPS saddle c = mu/(6g) satisfies E_EOM = 0 => exact Ward restoration!
    scale_saddle = mu_bmn / (6.0 * g)
    A_bmn_saddle = [scale_saddle * J1, scale_saddle * J2, scale_saddle * J3] + [
        np.zeros((3, 3), dtype=np.complex128) for _ in range(5)
    ]
    bmn_saddle_r5 = compute_d9_zp_diff(A_bmn_saddle, 5.0, mu_val=mu_bmn)
    assert bmn_saddle_r5["eom_norm"] < 1e-12, "BMN unstable saddle must satisfy E_EOM = 0!"
    assert abs(bmn_saddle_r5["delta_kv_minus_bfg"]) < 1e-11, "BMN unstable saddle must restore K_c V_c = V_c^BFG!"

    # Commuting-yet-anomalous off-shell control: diagonal A^0 = diag(1, -1) in BMN (mu = 3)
    # Commutator [A^a, A^b] = 0 AND [K_c, V_c] = 0, YET E_EOM = (mu/3)^2 A^0 != 0 => K_c V_c != V_c^BFG!
    A_comm_ctrl = [np.diag([1.0, -1.0]).astype(np.complex128)] + [
        np.zeros((2, 2), dtype=np.complex128) for _ in range(7)
    ]
    comm_ctrl = compute_d9_zp_diff(A_comm_ctrl, 5.0, mu_val=mu_bmn)
    assert comm_ctrl["comm_KV_norm"] < 1e-12, "Commuting control must have [K_c, V_c] = 0"
    assert comm_ctrl["eom_norm"] > 1e-2, "Commuting off-shell BMN control must have E_EOM != 0"
    assert abs(comm_ctrl["delta_kv_minus_bfg"]) > 1e-3, "Commuting off-shell control must have K_c V_c != V_c^BFG"

    res["bfss_vs_bmn_scan"] = {
        "mu_bmn": mu_bmn,
        "bmn_r0_exact_1half_bps_check": {
            "bos_8trans": bos_bfg_r0_8trans,
            "bos_longitudinal_x9": bos_x9_r0,
            "bos_bfg_ghost": bos_ghost_r0,
            "ferm_zp_physical_sign": ferm_zp_r0,
            "ferm_zp_opposite_sign": ferm_zp_r0_wrong,
            "exact_cancellation_err": bmn_r0_exact_err,
            "r_1e3_ward_check": bmn_r0_check,
        },
        "bfss_offshell_scan": bfss_offshell_scan,
        "bfss_offshell_r_slope": bfss_slope,
        "bmn_onshell_scan": bmn_onshell_scan,
        "bmn_unstable_saddle_r5": bmn_saddle_r5,
        "commuting_yet_anomalous_control": comm_ctrl,
    }

    # 4. BMN Fermion Gap Dichotomy: SO(6) axis vs SO(3) axis across r in [0.1, 2.0]
    r_bmn_gap = np.linspace(0.1, 2.0, 39)
    r_cross = mu_bmn / (4.0 * g)  # 0.75
    bmn_gap_scan = []
    for rv in r_bmn_gap:
        # Point BH (A=0, N=1):
        MF_so6_pt = g * rv * g9[8] + (mu_bmn / 4.0) * i_g123
        MF_so3_pt = g * rv * g9[0] + (mu_bmn / 4.0) * i_g123
        gap_so6_pt = float(np.min(np.abs(linalg.eigvalsh(herm(MF_so6_pt)))))
        gap_so3_pt = float(np.min(np.abs(linalg.eigvalsh(herm(MF_so3_pt)))))
        # Fuzzy sphere j=1 (A^i = (mu/(3g)) J^i):
        I3 = np.eye(3, dtype=np.complex128)
        MF_so6_fs = (
            g * rv * np.kron(g9[8], I3)
            - g * sum(np.kron(g9[k], scale_bps * [J1, J2, J3][k]) for k in range(3))
            + (mu_bmn / 4.0) * np.kron(i_g123, I3)
        )
        MF_so3_fs = (
            g * rv * np.kron(g9[0], I3)
            - g * sum(np.kron(g9[k], scale_bps * [J1, J2, J3][k]) for k in range(3))
            + (mu_bmn / 4.0) * np.kron(i_g123, I3)
        )
        gap_so6_fs = float(np.min(np.abs(linalg.eigvalsh(herm(MF_so6_fs)))))
        gap_so3_fs = float(np.min(np.abs(linalg.eigvalsh(herm(MF_so3_fs)))))
        bmn_gap_scan.append({
            "r": float(rv),
            "gap_so6_point": gap_so6_pt,
            "gap_so3_point": gap_so3_pt,
            "gap_so6_fuzzy_j1": gap_so6_fs,
            "gap_so3_fuzzy_j1": gap_so3_fs,
        })

    # Exact values at r = mu/(4g) = 0.75
    MF_so6_pt_c = g * r_cross * g9[8] + (mu_bmn / 4.0) * i_g123
    MF_so3_pt_c = g * r_cross * g9[0] + (mu_bmn / 4.0) * i_g123
    I3 = np.eye(3, dtype=np.complex128)
    MF_so6_fs_c = (
        g * r_cross * np.kron(g9[8], I3)
        - g * sum(np.kron(g9[k], scale_bps * [J1, J2, J3][k]) for k in range(3))
        + (mu_bmn / 4.0) * np.kron(i_g123, I3)
    )
    MF_so3_fs_c = (
        g * r_cross * np.kron(g9[0], I3)
        - g * sum(np.kron(g9[k], scale_bps * [J1, J2, J3][k]) for k in range(3))
        + (mu_bmn / 4.0) * np.kron(i_g123, I3)
    )
    g_so6_pt_c = float(np.min(np.abs(linalg.eigvalsh(herm(MF_so6_pt_c)))))
    g_so3_pt_c = float(np.min(np.abs(linalg.eigvalsh(herm(MF_so3_pt_c)))))
    g_so6_fs_c = float(np.min(np.abs(linalg.eigvalsh(herm(MF_so6_fs_c)))))
    g_so3_fs_c = float(np.min(np.abs(linalg.eigvalsh(herm(MF_so3_fs_c)))))
    assert g_so6_pt_c >= g * r_cross - 1e-12
    assert g_so6_fs_c >= g * r_cross - 1e-12
    assert g_so3_pt_c < 1e-13, f"Expected exact SO(3) point-BH zero mode at r=mu/(4g), got {g_so3_pt_c}"
    assert g_so3_fs_c > 0.5, f"Expected fuzzy-sphere lift along SO(3), got {g_so3_fs_c}"

    res["bmn_fermion_gap_dichotomy"] = {
        "r_cross": r_cross,
        "so6_anticomm_err": so6_anticomm_err,
        "so3_comm_err": so3_comm_err,
        "at_r_cross": {
            "gap_so6_point": g_so6_pt_c,
            "gap_so3_point": g_so3_pt_c,
            "gap_so6_fuzzy_j1": g_so6_fs_c,
            "gap_so3_fuzzy_j1": g_so3_fs_c,
        },
        "scan": bmn_gap_scan,
    }

    # 5. Sylvester-invariant bosonic tachyonic threshold r_tach across D in {3, 5, 9}
    #    - 2-matrix non-commuting magnetic flux A = (J_1, J_2) is tachyonic for ALL j >= 1/2 with r_tach = sqrt(j)
    #    - 3-matrix Pauli sphere A = (sigma_1, sigma_2, sigma_3) = 2*(J_1, J_2, J_3) at j=1/2 has r_tach = 1.0
    #    - 3-matrix higher-spin spheres (j >= 1) in massless BFSS have j(j-1) >= 0 (no BFG tachyon)
    tachyon_records = {}
    for label, D_loc, j_spin, n_active, scale_A in [
        ("D3_flux_j1", 3, 1.0, 2, 1.0),
        ("D5_pauli_jhalf", 5, 0.5, 3, 2.0),
        ("D9_flux_j3half", 9, 1.5, 2, 1.0),
        ("D9_flux_j2", 9, 2.0, 2, 1.0),
    ]:
        Js = [scale_A * J for J in build_su2_generators(j_spin)]
        N_loc = Js[0].shape[0]
        A_loc = [Js[k] for k in range(n_active)] + [
            np.zeros((N_loc, N_loc), dtype=np.complex128) for _ in range(D_loc - 1 - n_active)
        ]

        def min_eig_bfg(rv: float) -> float:
            ops = build_quadratic_bfg_operators(A_loc, rv, g=g, mu=0.0)
            return float(np.min(linalg.eigvalsh(ops["V_bfg"])))

        def min_eig_kv(rv: float) -> float:
            ops = build_quadratic_bfg_operators(A_loc, rv, g=g, mu=0.0)
            K_half = linalg.sqrtm(ops["K_c"])
            return float(np.min(linalg.eigvalsh(herm(K_half @ ops["V_tot"] @ K_half))))

        ops_at_1 = build_quadratic_bfg_operators(A_loc, 1.0, g=g, mu=0.0)
        v0_min = float(np.min(linalg.eigvalsh(ops_at_1["V_bfg"]))) - g * g * 1.0
        r_tach_bfg = math.sqrt(max(0.0, -v0_min)) / g
        r_tach_kv = float(optimize.brentq(min_eig_kv, 0.05, 5.0))
        # Verify Sylvester inertia match between V_tot and K_c^{1/2} V_tot K_c^{1/2} above & below r_tach_kv
        ops_below = build_quadratic_bfg_operators(A_loc, 0.85 * r_tach_kv, g=g, mu=0.0)
        ops_above = build_quadratic_bfg_operators(A_loc, 1.15 * r_tach_kv, g=g, mu=0.0)
        Kh_b = linalg.sqrtm(ops_below["K_c"])
        Kh_a = linalg.sqrtm(ops_above["K_c"])
        neg_vtot_b = int(np.sum(linalg.eigvalsh(ops_below["V_tot"]) < -1e-10))
        neg_kv_b = int(np.sum(linalg.eigvalsh(herm(Kh_b @ ops_below["V_tot"] @ Kh_b)) < -1e-10))
        neg_vtot_a = int(np.sum(linalg.eigvalsh(ops_above["V_tot"]) < -1e-10))
        neg_kv_a = int(np.sum(linalg.eigvalsh(herm(Kh_a @ ops_above["V_tot"] @ Kh_a)) < -1e-10))
        assert neg_vtot_b == neg_kv_b and neg_kv_b > 0
        assert neg_vtot_a == neg_kv_a and neg_kv_a == 0
        assert float(np.min(linalg.eigvalsh(ops_below["K_c"]))) >= 1.0 - 1e-12

        r_prof = np.linspace(0.3, 2.5, 23)
        tachyon_records[label] = {
            "D": D_loc,
            "j": j_spin,
            "n_active": n_active,
            "scale_A": scale_A,
            "r_tach_bfg": r_tach_bfg,
            "r_tach_kv": r_tach_kv,
            "sylvester_neg_below": neg_vtot_b,
            "sylvester_neg_above": neg_vtot_a,
            "r_profile": [float(x) for x in r_prof],
            "min_eig_bfg_profile": [min_eig_bfg(float(x)) for x in r_prof],
            "min_eig_kv_profile": [min_eig_kv(float(x)) for x in r_prof],
        }
    res["sylvester_tachyon"] = tachyon_records

    # 6. D=3 4th-order Yoshida symplectic Virial-Ward trajectory (T = 200.0)
    cbrt2 = 2.0 ** (1.0 / 3.0)
    w1 = 1.0 / (2.0 - cbrt2)
    w0 = -cbrt2 * w1
    c_y = [0.5 * w1, 0.5 * (w0 + w1), 0.5 * (w0 + w1), 0.5 * w1]
    d_y = [w1, w0, w1]
    dt = 0.0005
    n_steps = 400000
    q2, q3 = 1.0, 0.65
    v2, v3 = 0.35, -0.50
    E0 = (v2 * v2 + v3 * v3) + 4.0 * g * g * (q2 * q2) * (q3 * q3)
    max_E_err = 0.0
    sum_T_tr = 0.0
    sum_AE_tr = 0.0
    boundary_start = 2.0 * (q2 * v2 + q3 * v3)
    sample_t, sample_avg_T, sample_avg_AE, sample_E_err = [], [], [], []
    for step in range(1, n_steps + 1):
        for k in range(3):
            q2 += c_y[k] * dt * v2
            q3 += c_y[k] * dt * v3
            a2 = -4.0 * g * g * (q3 * q3) * q2
            a3 = -4.0 * g * g * (q2 * q2) * q3
            v2 += d_y[k] * dt * a2
            v3 += d_y[k] * dt * a3
        q2 += c_y[3] * dt * v2
        q3 += c_y[3] * dt * v3
        a2 = -4.0 * g * g * (q3 * q3) * q2
        a3 = -4.0 * g * g * (q2 * q2) * q3
        E_now = (v2 * v2 + v3 * v3) + 4.0 * g * g * (q2 * q2) * (q3 * q3)
        e_err = abs(E_now - E0)
        if e_err > max_E_err:
            max_E_err = e_err
        tr_kin = 2.0 * (v2 * v2 + v3 * v3)
        tr_AE = -2.0 * (q2 * a2 + q3 * a3)
        sum_T_tr += tr_kin
        sum_AE_tr += tr_AE
        if step % 5000 == 0:
            sample_t.append(step * dt)
            sample_avg_T.append(sum_T_tr / step)
            sample_avg_AE.append(sum_AE_tr / step)
            sample_E_err.append(e_err)

    boundary_end = 2.0 * (q2 * v2 + q3 * v3)
    T_total = n_steps * dt
    avg_2T = sum_T_tr / n_steps
    avg_AE = sum_AE_tr / n_steps
    boundary_term = (boundary_end - boundary_start) / T_total
    virial_exact_residual = abs((avg_2T - avg_AE) - boundary_term)
    virial_rel_diff = abs(avg_2T - avg_AE) / avg_AE
    assert max_E_err < 1e-6, f"Yoshida energy drift too large: {max_E_err}"
    assert virial_exact_residual < 1e-4, f"Exact Virial-Ward identity residual: {virial_exact_residual}"
    assert virial_rel_diff < 0.01, f"Time-avg Virial mismatch: {virial_rel_diff}"

    res["virial_ward_yoshida"] = {
        "T_total": T_total,
        "dt": dt,
        "n_steps": n_steps,
        "E0": E0,
        "max_energy_err": max_E_err,
        "avg_tr_2T": avg_2T,
        "avg_tr_AE": avg_AE,
        "boundary_term": boundary_term,
        "exact_virial_residual": virial_exact_residual,
        "relative_diff_2T_vs_AE": virial_rel_diff,
        "sample_t": sample_t,
        "sample_avg_2T": sample_avg_T,
        "sample_avg_AE": sample_avg_AE,
        "sample_E_err": sample_E_err,
    }

    # 7. Class (A) 1-loop Schwinger velocity potential baseline (fixed separation r, attractive V_eff < 0):
    #   V_eff^(D)(r, v) = -(1 / (2 sqrt(pi))) int_0^inf (ds / s^{3/2}) exp(-r^2 s) f_D(v s),
    #   f_D(x) = (D - 3) + 2 cosh(2 x) - (D - 1) cosh(x) = ((9 - D) / 2) x^2 + O(x^4):
    #   - D = 3 (4 supercharges, 2 complex fermions): f_3 = 2 cosh(2x) - 2 cosh(x) = 3 x^2 + ... -> V_lead = -(3/4) v^2 / r^3
    #   - D = 5 (8 supercharges, 4 complex fermions): f_5 = 2 + 2 cosh(2x) - 4 cosh(x) = 2 x^2 + ... -> V_lead = -(1/2) v^2 / r^3
    #   - D = 9 (16 supercharges, 8 complex fermions): f_9 = 6 + 2 cosh(2x) - 8 cosh(x) = x^4 + ... -> V_lead = -(15/16) v^4 / r^7
    v_list = [0.05, 0.1, 0.2]
    r_list_sch = [3.0, 5.0, 8.0]
    schwinger = {"D3": [], "D5": [], "D9": []}
    s_grid = np.linspace(1e-4, 8.0, 16000)
    ds = s_grid[1] - s_grid[0]
    for r_val in r_list_sch:
        for v_val in v_list:
            exp_fac = np.exp(-(r_val ** 2) * s_grid)
            f3 = 2.0 * np.cosh(2.0 * v_val * s_grid) - 2.0 * np.cosh(v_val * s_grid)
            f5 = 2.0 + 2.0 * np.cosh(2.0 * v_val * s_grid) - 4.0 * np.cosh(v_val * s_grid)
            f9 = 6.0 + 2.0 * np.cosh(2.0 * v_val * s_grid) - 8.0 * np.cosh(v_val * s_grid)
            pref = -ds / (2.0 * math.sqrt(math.pi))
            V3 = float(np.sum(exp_fac * f3 / (s_grid ** 1.5)) * pref)
            V5 = float(np.sum(exp_fac * f5 / (s_grid ** 1.5)) * pref)
            V9 = float(np.sum(exp_fac * f9 / (s_grid ** 1.5)) * pref)
            V3_lead = -0.75 * (v_val ** 2) / (r_val ** 3)
            V5_lead = -0.50 * (v_val ** 2) / (r_val ** 3)
            V9_lead = -(15.0 / 16.0) * (v_val ** 4) / (r_val ** 7)
            assert V3 < 0.0 and V5 < 0.0 and V9 < 0.0
            schwinger["D3"].append({"r": r_val, "v": v_val, "V_exact": V3, "V_lead": V3_lead, "ratio": V3 / V3_lead})
            schwinger["D5"].append({"r": r_val, "v": v_val, "V_exact": V5, "V_lead": V5_lead, "ratio": V5 / V5_lead})
            schwinger["D9"].append({"r": r_val, "v": v_val, "V_exact": V9, "V_lead": V9_lead, "ratio": V9 / V9_lead})
    assert abs(schwinger["D3"][-3]["ratio"] - 1.0) < 0.01
    assert abs(schwinger["D5"][-3]["ratio"] - 1.0) < 0.01
    assert abs(schwinger["D9"][-3]["ratio"] - 1.0) < 0.02
    res["schwinger_velocity_baseline"] = schwinger
    return res


# =============================================================================
# MODULE S2: Zero-Force BPS Dirac-Sea Tilt, 't Hooft Window & Real-Time Infall
# =============================================================================

def run_susy_infall_sim(
    N_r: int = 301,
    K_B: int = 4,
    v0: float = -3.0,
    t_final: float = 1.2,
    r_min: float = 0.3,
    r_max: float = 17.3,
    r0: float = 9.5,
    sigma_r: float = 1.1,
    R_BH: float = 1.5,
    g: float = 1.0,
) -> dict[str, Any]:
    """
    Exact real-time unitary radial wavepacket evolution for a probe approaching an
    N_BH=2 traceless commuting BPS black hole A^2 = diag(+R_BH, -R_BH) in D=2 (N=2 SUSY),
    with exact zero-point cancellation E_{0,0}(r) == 0 identically at every grid point!
    """
    r_grid = np.linspace(r_min, r_max, N_r)
    dr = float(r_grid[1] - r_grid[0])

    b_states = [(n1, n2) for n1 in range(K_B) for n2 in range(K_B - n1)]
    b_idx = {st: i for i, st in enumerate(b_states)}
    dB = len(b_states)

    G_B = np.zeros((dB, dB), dtype=np.float64)
    n_sum_arr = np.zeros(dB, dtype=np.float64)
    for i, (n1, n2) in enumerate(b_states):
        n_sum_arr[i] = n1 + n2
        if n1 + n2 + 1 < K_B:
            j1 = b_idx[(n1 + 1, n2)]
            G_B[j1, i] += 0.5 * (n1 + 1)
            G_B[i, j1] -= 0.5 * (n1 + 1)
            j2 = b_idx[(n1, n2 + 1)]
            G_B[j2, i] += 0.5 * (n2 + 1)
            G_B[i, j2] -= 0.5 * (n2 + 1)
    assert np.linalg.norm(G_B + G_B.T) < 1e-14

    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    i2 = np.eye(2, dtype=np.float64)
    F_z_tot = np.kron(sz, i2) + np.kron(i2, sz)
    F_x_diff = np.kron(sx, i2) - np.kron(i2, sx)

    dF = 4
    d_int = dB * dF
    I_int = sparse.eye(d_int, format="csc")
    G_int = sparse.kron(sparse.csc_matrix(G_B), sparse.eye(dF, format="csc"), format="csc")
    G_int_sq = G_int @ G_int

    diag_main = np.full(N_r, 2.0 / (dr * dr))
    diag_off = np.full(N_r - 1, -1.0 / (dr * dr))
    T_rad = 0.5 * sparse.diags([diag_off, diag_main, diag_off], [-1, 0, 1], format="csc")
    H_sparse = sparse.kron(T_rad, I_int, format="csc")

    d1_off = np.full(N_r - 1, 1.0 / (2.0 * dr))
    D1_r = sparse.diags([-d1_off, d1_off], [-1, 1], format="csc")

    dlnB_dr = 2.0 / r_grid - r_grid / (r_grid ** 2 + R_BH ** 2)
    Diag_alpha = sparse.diags(dlnB_dr, 0, format="csc")
    Diag_alpha2 = sparse.diags(dlnB_dr ** 2, 0, format="csc")

    Cross_r = -0.5 * (D1_r @ Diag_alpha + Diag_alpha @ D1_r)
    H_sparse = H_sparse + sparse.kron(Cross_r, G_int, format="csc")
    H_sparse = H_sparse - 0.5 * sparse.kron(Diag_alpha2, G_int_sq, format="csc")

    Omega_r = g * np.sqrt(r_grid ** 2 + R_BH ** 2)
    B_en_diag = sparse.diags(2.0 * n_sum_arr + 2.0, 0, format="csc")
    H_sparse = H_sparse + sparse.kron(
        sparse.diags(Omega_r, 0, format="csc"),
        sparse.kron(B_en_diag, sparse.eye(dF, format="csc"), format="csc"),
        format="csc",
    )
    H_sparse = H_sparse + sparse.kron(
        sparse.diags(g * r_grid, 0, format="csc"),
        sparse.kron(sparse.eye(dB, format="csc"), sparse.csc_matrix(F_z_tot), format="csc"),
        format="csc",
    )
    H_sparse = H_sparse - sparse.kron(
        sparse.eye(N_r, format="csc"),
        sparse.kron(sparse.eye(dB, format="csc"), sparse.csc_matrix(g * R_BH * F_x_diff), format="csc"),
        format="csc",
    )
    herm_err = float(sparse.linalg.norm(H_sparse - H_sparse.conj().T))
    assert herm_err < 1e-12

    # Instantaneous fermion ground states |gs_F(r_j)> and exact zero-point check
    gs_F = np.zeros((N_r, dF), dtype=np.float64)
    max_zp_err = 0.0
    for j, rv in enumerate(r_grid):
        HF_j = g * (rv * F_z_tot - R_BH * F_x_diff)
        wF, VF = linalg.eigh(HF_j)
        gs_F[j] = VF[:, 0]
        if gs_F[j, 3] < 0.0:  # smooth sign fixing along asymptotic |1,1>
            gs_F[j] = -gs_F[j]
        max_zp_err = max(max_zp_err, abs(2.0 * Omega_r[j] + wF[0]))
    assert max_zp_err < 1e-12

    # Initial wavepacket in instantaneous SUSY ground state |0,0>_B x |gs_F(r)>
    chi_r = np.exp(-0.5 * ((r_grid - r0) / sigma_r) ** 2) * np.exp(1j * v0 * (r_grid - r0))
    chi_r /= np.linalg.norm(chi_r)
    psi0 = np.zeros((N_r, dB, dF), dtype=np.complex128)
    psi0[:, 0, :] = chi_r[:, None] * gs_F
    psi0_flat = psi0.reshape(-1)
    assert abs(np.linalg.norm(psi0_flat) - 1.0) < 1e-13

    # Exact Krylov unitary evolution across 25 time points
    n_times = 25
    t_vals = np.linspace(0.0, t_final, n_times)
    dt_step = float(t_vals[1] - t_vals[0])
    psi = psi0_flat.copy()

    # Exact asymptotic fermion ground state |gs_F(inf)> = |1, 1> (index 3, eigenvalue -2*g*r).
    # For the 2D isotropic radial Laguerre basis phi_n^{(B)}(rho) = sqrt(2 B) exp(-B rho^2 / 2) L_n(B rho^2)
    # (matching G_B[n+1, n] = +(n+1)/2), the exact Laplace transform gives:
    #   <0_{B_bare} | n_{B_sq}> = (2 sqrt(B_bare B_sq) / (B_bare + B_sq)) * ((B_bare - B_sq)/(B_bare + B_sq))^n.
    # With B_bare = g r and B_sq = g r / sqrt(Z), (B_bare - B_sq)/(B_bare + B_sq) = (sqrt(Z) - 1)/(sqrt(Z) + 1) > 0!
    Z_r = 1.0 + (R_BH / r_grid) ** 2
    # Single-color 2D complex-boson Laguerre vacuum amplitude overlap <0_bare(r) | 0_sq(r)>:
    ov_B1_r = (2.0 * (Z_r ** 0.25)) / (1.0 + np.sqrt(Z_r))
    ratio_r = (np.sqrt(Z_r) - 1.0) / (np.sqrt(Z_r) + 1.0)
    # Build <0,0_bare | n1,n2_sq>(r) of shape (N_r, dB)
    ov_B_00_to_n = np.zeros((N_r, dB), dtype=np.float64)
    for i, (n1, n2) in enumerate(b_states):
        ov_B_00_to_n[:, i] = (ov_B1_r ** 2) * (ratio_r ** (n1 + n2))

    # Asymptotic fermion vacuum |1,1> is index 3
    traj_r_mean = []
    traj_Vu_susy = []
    traj_Vu_bos_only = []
    traj_Vu_bos_squeezed_dict = []
    traj_Vu_dressed_susy = []
    traj_Vu_bos_nonadiabatic = []
    traj_Vu_bos_static_sq = []
    traj_Vu_ferm_static_tilt = []
    traj_p_inst_gs = []
    traj_norm_err = []
    traj_top_bos = []

    top_b_mask = np.array([n1 + n2 == K_B - 1 for (n1, n2) in b_states], dtype=bool)
    ferm_inf_prob_r = gs_F[:, 3] ** 2

    for idx_t in range(n_times):
        psi_3 = psi.reshape(N_r, dB, dF)
        prob_r = np.sum(np.abs(psi_3) ** 2, axis=(1, 2))
        norm_err = abs(float(np.sum(prob_r)) - 1.0)
        r_mean = float(np.sum(r_grid * prob_r))
        top_bos = float(np.sum(np.abs(psi_3[:, top_b_mask, :]) ** 2))

        # Full SUSY adiabatically dressed dictionary: project onto |0,0_sq(r)> x |gs_F(r)>
        amp_inst = np.einsum("jf,jf->j", gs_F, psi_3[:, 0, :])
        p_inst = float(np.sum(np.abs(amp_inst) ** 2))
        Vu_dressed_susy = max(0.0, 1.0 - p_inst)

        # Bare bosonic vacuum projection (tracing over fermion + radial): |0,0_bare(r)> x I_F
        amp_bos0_f = np.einsum("jn,jnf->jf", ov_B_00_to_n, psi_3)
        p_bos_bare0 = float(np.sum(np.abs(amp_bos0_f) ** 2))
        Vu_bos_only = max(0.0, 1.0 - p_bos_bare0)

        # Bare SUSY asymptotic vacuum projection: |0,0_bare(r)> x |gs_F(inf)> (index f=3)
        p_susy_bare0 = float(np.sum(np.abs(amp_bos0_f[:, 3]) ** 2))
        Vu_susy = max(0.0, 1.0 - p_susy_bare0)

        # Boson-only dressed dictionary (exact squeezed boson vacuum, undressed asymptotic fermion): |0,0_sq(r)> x |gs_F(inf)>
        p_bos_sq_dict = float(np.sum(np.abs(psi_3[:, 0, 3]) ** 2))
        Vu_bos_squeezed_dict = max(0.0, 1.0 - p_bos_sq_dict)

        # Decomposition of bosonic infidelity into non-adiabatic excitation vs static geometric squeezing
        p_bos_inst0 = float(np.sum(np.abs(psi_3[:, 0, :]) ** 2))
        Vu_bos_nonadiabatic = max(0.0, 1.0 - p_bos_inst0)
        Vu_bos_static_sq = float(np.sum(prob_r * (1.0 - ov_B1_r ** 4)))
        Vu_ferm_static_tilt = float(np.sum(prob_r * (1.0 - ferm_inf_prob_r)))

        traj_r_mean.append(r_mean)
        traj_Vu_susy.append(Vu_susy)
        traj_Vu_bos_only.append(Vu_bos_only)
        traj_Vu_bos_squeezed_dict.append(Vu_bos_squeezed_dict)
        traj_Vu_dressed_susy.append(Vu_dressed_susy)
        traj_Vu_bos_nonadiabatic.append(Vu_bos_nonadiabatic)
        traj_Vu_bos_static_sq.append(Vu_bos_static_sq)
        traj_Vu_ferm_static_tilt.append(Vu_ferm_static_tilt)
        traj_p_inst_gs.append(p_inst)
        traj_norm_err.append(norm_err)
        traj_top_bos.append(top_bos)

        if idx_t < n_times - 1:
            psi = expm_multiply(-1j * dt_step * H_sparse, psi)

    assert max(traj_norm_err) < 1e-11, f"Non-unitary evolution: {max(traj_norm_err)}"
    return {
        "N_r": N_r,
        "K_B": K_B,
        "v0": v0,
        "t_final": t_final,
        "R_BH": R_BH,
        "max_zp_err": max_zp_err,
        "max_norm_err": max(traj_norm_err),
        "max_top_bos": max(traj_top_bos),
        "t_vals": [float(x) for x in t_vals],
        "r_mean": traj_r_mean,
        "Vu_susy": traj_Vu_susy,
        "Vu_bos_only": traj_Vu_bos_only,
        "Vu_bos_squeezed_dict": traj_Vu_bos_squeezed_dict,
        "Vu_dressed_susy": traj_Vu_dressed_susy,
        "Vu_bos_nonadiabatic": traj_Vu_bos_nonadiabatic,
        "Vu_bos_static_sq": traj_Vu_bos_static_sq,
        "Vu_ferm_static_tilt": traj_Vu_ferm_static_tilt,
        "p_inst_gs": traj_p_inst_gs,
        "final_r_mean": traj_r_mean[-1],
        "final_Vu_susy": traj_Vu_susy[-1],
        "final_Vu_bos_only": traj_Vu_bos_only[-1],
        "final_Vu_bos_squeezed_dict": traj_Vu_bos_squeezed_dict[-1],
        "final_Vu_dressed_susy": traj_Vu_dressed_susy[-1],
        "final_Vu_bos_nonadiabatic": traj_Vu_bos_nonadiabatic[-1],
        "final_Vu_bos_static_sq": traj_Vu_bos_static_sq[-1],
        "final_Vu_ferm_static_tilt": traj_Vu_ferm_static_tilt[-1],
        "final_ratio_susy_to_bos": traj_Vu_susy[-1] / max(1e-15, traj_Vu_bos_only[-1]),
        "final_suppression_dressed_vs_bare": traj_Vu_susy[-1] / max(1e-15, traj_Vu_dressed_susy[-1]),
        "final_p_inst_gs": traj_p_inst_gs[-1],
    }


def audit_s2_fermionic_tilt_infall() -> dict[str, Any]:
    print("[S2] Fermionic Dirac-sea tilt, 't Hooft validity window & real-time SUSY infall...")
    res: dict[str, Any] = {}

    # 1. Exact g-independence & N_BH=2 SO(D) irreducibility
    R_BH = 1.0
    r_test = 1.8
    Z_test = 1.0 + (R_BH / r_test) ** 2
    g_overlaps = {}
    for g_val in (0.1, 1.0, 10.0):
        # Single-color D=2 Dirac Hamiltonian H_F = g (r sz - R sx)
        sz = np.array([[1.0, 0.0], [0.0, -1.0]])
        sx = np.array([[0.0, 1.0], [1.0, 0.0]])
        _, V = linalg.eigh(g_val * (r_test * sz - R_BH * sx))
        ov_sq = float(abs(V[1, 0]) ** 2)  # overlap squared with asymptotic |1>
        exact_ov_sq = 0.5 * (1.0 + 1.0 / math.sqrt(Z_test))
        assert abs(ov_sq - exact_ov_sq) < 1e-13
        g_overlaps[f"g_{g_val}"] = ov_sq
    assert abs(g_overlaps["g_0.1"] - g_overlaps["g_10.0"]) < 1e-14

    # N_BH=2 SO(2) irreducibility: optimize global spinor rotation angle phi in [0, 2pi)
    th = math.atan2(R_BH, r_test)
    c_half = math.cos(0.5 * th)
    s_half = math.sin(0.5 * th)
    # Color 1 tilted by +th, Color 2 tilted by -th => global rotation by phi gives product overlap:
    #   f(phi) = cos^2((th - phi)/2) * cos^2((th + phi)/2) = (1/4) (cos th + cos phi)^2
    phis = np.linspace(0.0, 2.0 * math.pi, 721)
    max_rot_ov = float(np.max(0.25 * (math.cos(th) + np.cos(phis)) ** 2))
    analytic_max_rot = 0.25 * (1.0 + 1.0 / math.sqrt(Z_test)) ** 2
    assert abs(max_rot_ov - analytic_max_rot) < 1e-12
    assert max_rot_ov < 1.0 - 1e-3

    # Exact single-mode crossover Z_star^{(R)} where (1 + Z^{-1/2})/2 == 2 Z^{1/4}/(1 + Z^{1/2})
    # (1 complex Dirac fermion mode vs. 1 real bosonic oscillator squared overlap)
    # and complex-mode crossover Z_star^{(C)} where (1 + Z^{-1/2})/2 == (2 Z^{1/4}/(1 + Z^{1/2}))^2
    # (1 complex Dirac fermion mode vs. 1 complex bosonic mode = 2 real oscillators).
    def single_mode_diff(Z_val: float) -> float:
        f_ferm = 0.5 * (1.0 + Z_val ** (-0.5))
        f_bos = (2.0 * (Z_val ** 0.25)) / (1.0 + math.sqrt(Z_val))
        return f_ferm - f_bos

    def complex_mode_diff(Z_val: float) -> float:
        f_ferm = 0.5 * (1.0 + Z_val ** (-0.5))
        f_bos_c = ((2.0 * (Z_val ** 0.25)) / (1.0 + math.sqrt(Z_val))) ** 2
        return f_ferm - f_bos_c

    Z_star = float(optimize.brentq(single_mode_diff, 1.5, 300.0))
    Z_star_complex = float(optimize.brentq(complex_mode_diff, 1.5, 100.0))
    # Exact closed-form golden-ratio crossover Z_*^{(C)} = 9 + 4 sqrt(5) where p_F = p_B^{(C)} = (sqrt(5)-1)/2
    Z_star_complex_exact = 9.0 + 4.0 * math.sqrt(5.0)
    phi_inv_exact = 0.5 * (math.sqrt(5.0) - 1.0)
    assert abs(Z_star_complex - Z_star_complex_exact) < 1e-11
    assert abs(0.5 * (1.0 + Z_star_complex_exact ** (-0.5)) - phi_inv_exact) < 1e-14
    assert abs(((2.0 * (Z_star_complex_exact ** 0.25)) / (1.0 + math.sqrt(Z_star_complex_exact))) ** 2 - phi_inv_exact) < 1e-14

    # M2 negative control (non-centered parallel shift A^2 = R I_2 => global spin rotation removes tilt)
    # vs. centered N_BH = 3 traceless equal-radius background (irreducible via AM-GM)
    r_nc, R_nc = 2.0, 1.0
    sz2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    sx2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    M_nc = r_nc * sz2 - R_nc * sx2
    alpha_nc = math.atan2(R_nc, r_nc)
    U_nc = linalg.expm(-0.5j * alpha_nc * sy2)
    _, V_nc = linalg.eigh(M_nc)
    occ_nc = V_nc[:, 0]
    ref_nc = np.array([0.0, 1.0], dtype=np.complex128)
    ov_nc_before = float(abs(np.vdot(ref_nc, occ_nc)) ** 4)
    ov_nc_after = float(abs(np.vdot(ref_nc, U_nc @ occ_nc)) ** 4)
    rot_res_nc = float(np.linalg.norm(U_nc @ M_nc @ U_nc.conj().T - math.hypot(r_nc, R_nc) * sz2))
    assert abs(ov_nc_after - 1.0) < 1e-14 and rot_res_nc < 1e-14

    # Centered N_BH = 3 equilateral background in (X^2, X^3) plane (sum_i x_i = 0, |x_i| = R_BH):
    # verify exact invariance under the SO(2) stabilizer of e_1 (n_1 = 1, n_perp = 0) and
    # strict AM-GM drop for every tilting rotation (n_1 < 1)!
    c_n3 = r_test / math.hypot(r_test, R_BH)
    s_n3 = R_BH / math.hypot(r_test, R_BH)
    ang3 = np.array([0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0])
    x3 = np.stack([np.cos(ang3), np.sin(ang3)], axis=1)  # sum = 0
    assert np.linalg.norm(np.sum(x3, axis=0)) < 1e-14
    unrot_n3 = (0.5 * (1.0 + c_n3)) ** 3
    # Explicit SO(2) stabilizer rotation around e_1 by psi_stab = 0.7 rad (keeps n_1 = 1)
    psi_stab = 0.7
    R_stab = np.array([[math.cos(psi_stab), -math.sin(psi_stab)], [math.sin(psi_stab), math.cos(psi_stab)]])
    x3_stab = x3 @ R_stab.T
    stab_n3 = float(np.prod(0.5 * (1.0 + 1.0 * c_n3 - s_n3 * (x3_stab @ np.array([0.0, 0.0])))))
    assert abs(stab_n3 - unrot_n3) < 1e-14
    max_n3_rot = 0.0
    for beta in np.linspace(0.05, math.pi, 40):
        for phi in np.linspace(0.0, 2.0 * math.pi, 36, endpoint=False):
            n1 = math.cos(beta)
            n_perp = math.sin(beta) * np.array([math.cos(phi), math.sin(phi)])
            ai = 0.5 * (1.0 + n1 * c_n3 - s_n3 * (x3 @ n_perp))
            ov3 = float(np.prod(ai))
            max_n3_rot = max(max_n3_rot, ov3)
    assert max_n3_rot < unrot_n3

    # Exact dimension-dependent weak-coupling threshold at R_BH = r_strong (R3):
    #   r_{1/2}^{(B)} > R_BH  <=>  lambda_eff(r_{1/2}^{(B)}) < 1
    #   <=>  (D - 1) * N_BH > ln(1/2) / ln(4 sqrt(2) / (1 + sqrt(2))^2) approx 23.19835
    pB_Z2_complex = (4.0 * math.sqrt(2.0)) / ((1.0 + math.sqrt(2.0)) ** 2)
    pF_Z2_complex = 0.5 * (1.0 + 1.0 / math.sqrt(2.0))
    m_crit_bos = math.log(0.5) / math.log(pB_Z2_complex)
    m_crit_ferm = math.log(0.5) / math.log(pF_Z2_complex)
    dim_thresholds: dict[str, Any] = {}
    for D_val in (2, 3, 5, 9):
        n_modes = D_val - 1
        N_min_bos_lt1 = int(math.floor(m_crit_bos / n_modes)) + 1
        N_min_ferm_lt1 = int(math.floor(m_crit_ferm / n_modes)) + 1
        # Also compute exact r_{1/2}/R and lambda_eff at N_min_bos_lt1 and at N = 8, plus strict weak-coupling lambda_eff < 0.1
        def solve_r_over_R(n_m: int, N_v: int, is_ferm: bool) -> float:
            def fn(x: float) -> float:
                Zv = 1.0 + 1.0 / (x ** 2)
                if is_ferm:
                    return (0.5 * (1.0 + Zv ** (-0.5))) ** (n_m * N_v) - 0.5
                return ((2.0 * (Zv ** 0.25)) / (1.0 + math.sqrt(Zv))) ** (2 * n_m * N_v) - 0.5
            return float(optimize.brentq(fn, 1e-3, 500.0))

        rB_at_min = solve_r_over_R(n_modes, N_min_bos_lt1, False)
        rB_below_min = solve_r_over_R(n_modes, max(1, N_min_bos_lt1 - 1), False)
        assert rB_at_min > 1.0 and (N_min_bos_lt1 == 1 or rB_below_min < 1.0)
        # Strict weak-coupling threshold lambda_eff < 0.1 <=> r_{1/2} / R > 10^{1/3}
        x_01 = 10.0 ** (1.0 / 3.0)
        Z_01 = 1.0 + 1.0 / (x_01 ** 2)
        pB_01_c = ((2.0 * (Z_01 ** 0.25)) / (1.0 + math.sqrt(Z_01))) ** 2
        pF_01_c = 0.5 * (1.0 + Z_01 ** (-0.5))
        N_min_bos_lt01 = int(math.floor((math.log(0.5) / math.log(pB_01_c)) / n_modes)) + 1
        N_min_ferm_lt01 = int(math.floor((math.log(0.5) / math.log(pF_01_c)) / n_modes)) + 1
        rB_N8 = solve_r_over_R(n_modes, 8, False)
        rF_N8 = solve_r_over_R(n_modes, 8, True)
        dim_thresholds[f"D_{D_val}"] = {
            "D": D_val,
            "transverse_complex_modes_per_color": n_modes,
            "N_min_bos_lambda_lt_1": N_min_bos_lt1,
            "N_min_ferm_lambda_lt_1": N_min_ferm_lt1,
            "N_min_bos_lambda_lt_0p1": N_min_bos_lt01,
            "N_min_ferm_lambda_lt_0p1": N_min_ferm_lt01,
            "rB_over_R_at_N_min_bos": rB_at_min,
            "lambda_B_at_N_min_bos": rB_at_min ** (-3.0),
            "rB_over_R_at_N8": rB_N8,
            "lambda_B_at_N8": rB_N8 ** (-3.0),
            "rF_over_R_at_N8": rF_N8,
            "lambda_F_at_N8": rF_N8 ** (-3.0),
        }
    assert dim_thresholds["D_2"]["N_min_bos_lambda_lt_1"] == 24
    assert dim_thresholds["D_3"]["N_min_bos_lambda_lt_1"] == 12
    assert dim_thresholds["D_5"]["N_min_bos_lambda_lt_1"] == 6
    assert dim_thresholds["D_9"]["N_min_bos_lambda_lt_1"] == 3

    # Verify fermionic overlap < bosonic overlap for all 1 < Z < Z_star (and 1 < Z < 16 proved in Lean!)
    Z_curve = np.geomspace(1.001, 400.0, 140)
    f_ferm_curve = 0.5 * (1.0 + Z_curve ** (-0.5))
    f_bos_curve = (2.0 * (Z_curve ** 0.25)) / (1.0 + np.sqrt(Z_curve))
    f_bos_complex_curve = f_bos_curve ** 2
    assert np.all(f_ferm_curve[Z_curve < Z_star - 1e-3] < f_bos_curve[Z_curve < Z_star - 1e-3])
    assert np.all(f_ferm_curve[Z_curve < Z_star_complex - 1e-3] < f_bos_complex_curve[Z_curve < Z_star_complex - 1e-3])
    r_star_over_R = 1.0 / math.sqrt(Z_star - 1.0)
    r_star_complex_over_R = 1.0 / math.sqrt(Z_star_complex - 1.0)

    res["dirac_tilt_fundamentals"] = {
        "g_independence_overlaps": g_overlaps,
        "n2_so2_max_global_rot_overlap": max_rot_ov,
        "n2_so2_analytic_bound": analytic_max_rot,
        "non_centered_parallel_shift_before": ov_nc_before,
        "non_centered_parallel_shift_after": ov_nc_after,
        "non_centered_rot_residual": rot_res_nc,
        "centered_n3_unrotated_single_factor": float(unrot_n3),
        "centered_n3_e1_stabilizer_single_factor": float(stab_n3),
        "centered_n3_max_tilted_grid_single_factor": float(max_n3_rot),
        "centered_n3_full_D3_unrotated_overlap": float(unrot_n3 ** 2),
        "centered_n3_full_D3_e1_stabilizer_overlap": float(stab_n3 ** 2),
        "centered_n3_full_D3_max_tilted_grid_overlap": float(max_n3_rot ** 2),
        "centered_n3_grid_min_beta_rad": 0.05,
        "weak_coupling_dimension_thresholds": {
            "m_crit_bos_exact": m_crit_bos,
            "m_crit_ferm_exact": m_crit_ferm,
            "by_dimension": dim_thresholds,
        },
        "single_mode_crossover_Z_star": Z_star,
        "single_mode_crossover_r_over_R": r_star_over_R,
        "complex_mode_crossover_Z_star": Z_star_complex,
        "complex_mode_crossover_Z_star_exact_9_plus_4sqrt5": Z_star_complex_exact,
        "complex_mode_crossover_overlap_exact_phi_inv": phi_inv_exact,
        "complex_mode_crossover_r_over_R": r_star_complex_over_R,
        "Z_curve": [float(x) for x in Z_curve],
        "fermion_single_mode_curve": [float(x) for x in f_ferm_curve],
        "boson_single_mode_curve": [float(x) for x in f_bos_curve],
        "boson_complex_mode_curve": [float(x) for x in f_bos_complex_curve],
    }

    # 2. N_BH in [2, 8192] scaling & canonical 't Hooft strong-coupling validity window (Itzhaki et al. 1998)
    # Canonical QM convention: [X] = E^{-1/2}, [g] = E^{3/2}, energy separation U = g * r:
    #   lambda_eff(r; g, N_BH) = g^2 N_BH / U^3 = g^2 N_BH / (g r)^3 = N_BH / (g r^3),
    #   r_strong(g, N_BH) = (N_BH / g)^{1/3}  <=>  U_strong = g r_strong = (g^2 N_BH)^{1/3}.
    def canonical_lambda_eff(r_val: float, g_val: float, N_val: float) -> float:
        U_val = g_val * r_val
        val1 = (g_val ** 2) * N_val / (U_val ** 3)
        val2 = N_val / (g_val * (r_val ** 3))
        assert abs(val1 - val2) < 1e-14 * max(1.0, val1)
        return val1

    # Explicit general-g canonical check (e.g. g=2, N=16, r=4 => lambda_eff = 16 / (2 * 64) = 0.125)
    lam_g2_check = canonical_lambda_eff(r_val=4.0, g_val=2.0, N_val=16.0)
    assert abs(lam_g2_check - 0.125) < 1e-15

    # In D=9 BFSS (D - 1 = 8 complex modes per color):
    #   Fermionic overlap squared (8 complex Dirac modes per color):
    #     P_F(r) = [(1 + Z^{-1/2})/2]^{8 N_BH}  =>  r_{1/2}^{(F)} ~ R_BH sqrt(8 N_BH / (4 ln 2))
    #   Bosonic squeezing overlap squared (8 transverse complex modes = 16 real oscillators per color;
    #   1 parallel mode squeezed by Z^{-1/2} and 7 orthogonal modes squeezed by Z^{+1/2} share identical overlap):
    #     P_B(r) = [2 Z^{1/4} / (1 + Z^{1/2})]^{16 N_BH}  =>  r_{1/2}^{(B)} ~ R_BH (8 N_BH / (16 ln 2))^{1/4}
    N_list = [2, 4, 8, 16, 32, 64, 128, 256, 512, 2048, 8192]
    g_ref = 1.0
    scaling_rows = []
    for N_bh in N_list:
        def eq_F(rv: float) -> float:
            Zv = 1.0 + (R_BH / rv) ** 2
            return (0.5 * (1.0 + Zv ** (-0.5))) ** (8 * N_bh) - 0.5

        def eq_B(rv: float) -> float:
            Zv = 1.0 + (R_BH / rv) ** 2
            return ((2.0 * (Zv ** 0.25)) / (1.0 + math.sqrt(Zv))) ** (16 * N_bh) - 0.5

        rF = float(optimize.brentq(eq_F, 0.05, 5000.0))
        rB = float(optimize.brentq(eq_B, 0.05, 5000.0))
        lam_F_fixed = canonical_lambda_eff(rF, g_ref, float(N_bh))
        lam_B_fixed = canonical_lambda_eff(rB, g_ref, float(N_bh))
        r_strong = (float(N_bh) / g_ref) ** (1.0 / 3.0)
        lam_F_horizon = canonical_lambda_eff(rF * r_strong, g_ref, float(N_bh))
        lam_B_horizon = canonical_lambda_eff(rB * r_strong, g_ref, float(N_bh))
        # Verify exact g-independence of lambda_F / lambda_B across g = 0.5, 1.0, 2.0
        for g_alt in (0.5, 2.0):
            ratio_alt = canonical_lambda_eff(rF, g_alt, float(N_bh)) / canonical_lambda_eff(rB, g_alt, float(N_bh))
            assert abs(ratio_alt - lam_F_fixed / lam_B_fixed) < 1e-13 * (lam_F_fixed / lam_B_fixed)
        scaling_rows.append({
            "N_BH": N_bh,
            "r_half_F": rF,
            "r_half_B": rB,
            "ratio_F_over_B": rF / rB,
            "lambda_eff_F_fixedR": lam_F_fixed,
            "lambda_eff_B_fixedR": lam_B_fixed,
            "lambda_eff_F_horizon": lam_F_horizon,
            "lambda_eff_B_horizon": lam_B_horizon,
        })

    Ns = np.array([row["N_BH"] for row in scaling_rows], dtype=np.float64)
    rFs = np.array([row["r_half_F"] for row in scaling_rows], dtype=np.float64)
    rBs = np.array([row["r_half_B"] for row in scaling_rows], dtype=np.float64)
    lFs = np.array([row["lambda_eff_F_fixedR"] for row in scaling_rows], dtype=np.float64)
    lBs = np.array([row["lambda_eff_B_fixedR"] for row in scaling_rows], dtype=np.float64)

    exp_rF = float(np.polyfit(np.log(Ns[-4:]), np.log(rFs[-4:]), 1)[0])
    exp_rB = float(np.polyfit(np.log(Ns[-4:]), np.log(rBs[-4:]), 1)[0])
    exp_lF = float(np.polyfit(np.log(Ns[-4:]), np.log(lFs[-4:]), 1)[0])
    exp_lB = float(np.polyfit(np.log(Ns[-4:]), np.log(lBs[-4:]), 1)[0])
    assert 0.495 < exp_rF < 0.505, f"Expected N^0.5 fermionic scaling, got {exp_rF}"
    assert 0.245 < exp_rB < 0.275, f"Expected asymptotic N^0.25 bosonic scaling, got {exp_rB}"
    assert -0.51 < exp_lF < -0.49, f"Expected N^-0.5 fermion lambda_eff scaling, got {exp_lF}"
    assert 0.17 < exp_lB < 0.26, f"Expected positive asymptotic N^+0.25 boson lambda_eff scaling, got {exp_lB}"
    row_512 = [r for r in scaling_rows if r["N_BH"] == 512][0]
    assert row_512["lambda_eff_F_fixedR"] < 0.02
    assert row_512["lambda_eff_B_fixedR"] > 3.0

    # Non-commuting D=5, j=1 fuzzy sphere shift of Dirac-sea overlap vs commuting same-Frobenius control
    g5 = build_gamma_matrices(5)
    J1, J2, J3 = build_su2_generators(1.0)
    r_nc = 3.0
    # Non-commuting: A^2=J1, A^3=J2, A^4=J3 (sum Tr(A^2) = 6)
    M_nc = np.kron(g5[0], r_nc * np.eye(3)) - (
        np.kron(g5[1], J1) + np.kron(g5[2], J2) + np.kron(g5[3], J3)
    )
    # Commuting same-Frobenius control: A^2 = sqrt(2)*diag(1, 0, -1) (Tr(A^2) = 4? Use sqrt(3)*diag(1,0,-1) -> Tr = 6!)
    A_eqf = math.sqrt(3.0) * np.diag([1.0, 0.0, -1.0]).astype(np.complex128)
    M_cm = np.kron(g5[0], r_nc * np.eye(3)) - np.kron(g5[1], A_eqf)
    # Compute exact Dirac-sea overlap |det(V_inf^H V_r)|^2 (Slater determinant of negative-energy subspaces)
    w_inf, V_inf = linalg.eigh(herm(np.kron(g5[0], r_nc * np.eye(3))))
    U_inf_neg = V_inf[:, w_inf < 0.0]
    w_nc, V_nc = linalg.eigh(herm(M_nc))
    w_cm, V_cm = linalg.eigh(herm(M_cm))
    ov_nc = float(abs(linalg.det(U_inf_neg.conj().T @ V_nc[:, w_nc < 0.0])) ** 2)
    ov_cm = float(abs(linalg.det(U_inf_neg.conj().T @ V_cm[:, w_cm < 0.0])) ** 2)
    assert ov_nc < ov_cm

    res["scaling_and_thooft_window"] = {
        "canonical_lambda_eff_g2_N16_r4": lam_g2_check,
        "rows": scaling_rows,
        "fitted_exp_rF": exp_rF,
        "fitted_exp_rB": exp_rB,
        "fitted_exp_lambda_F": exp_lF,
        "fitted_exp_lambda_B": exp_lB,
        "noncommuting_d5_j1_overlap": ov_nc,
        "commuting_same_frob_overlap": ov_cm,
    }

    # 3. Real-time zero-point-cancelled N_BH=2, D=2 radial infall + static control + K_B & N_r convergence
    sim_main = run_susy_infall_sim(N_r=301, K_B=4, v0=-3.0, t_final=1.2)
    sim_static = run_susy_infall_sim(N_r=301, K_B=4, v0=0.0, t_final=1.2)
    sim_kb5 = run_susy_infall_sim(N_r=301, K_B=5, v0=-3.0, t_final=1.2)
    sim_nr451 = run_susy_infall_sim(N_r=451, K_B=4, v0=-3.0, t_final=1.2)

    assert sim_main["final_ratio_susy_to_bos"] > 10.0
    assert sim_main["final_p_inst_gs"] > 0.99
    assert abs(sim_static["final_r_mean"] - 9.5) < 0.02
    assert abs(sim_main["final_Vu_susy"] - sim_kb5["final_Vu_susy"]) < 1e-4
    assert abs(sim_main["final_Vu_susy"] - sim_nr451["final_Vu_susy"]) < 5e-4

    res["realtime_susy_infall"] = {
        "main_N301_KB4": sim_main,
        "static_v0_control": {
            "final_r_mean": sim_static["final_r_mean"],
            "final_Vu_susy": sim_static["final_Vu_susy"],
            "final_Vu_bos_only": sim_static["final_Vu_bos_only"],
            "final_p_inst_gs": sim_static["final_p_inst_gs"],
            "r_mean_traj": sim_static["r_mean"],
            "Vu_susy_traj": sim_static["Vu_susy"],
        },
        "convergence_KB5": {
            "final_Vu_susy": sim_kb5["final_Vu_susy"],
            "final_Vu_bos_only": sim_kb5["final_Vu_bos_only"],
            "abs_diff_Vu_susy": abs(sim_main["final_Vu_susy"] - sim_kb5["final_Vu_susy"]),
            "max_top_bos": sim_kb5["max_top_bos"],
        },
        "convergence_Nr451": {
            "final_Vu_susy": sim_nr451["final_Vu_susy"],
            "final_Vu_bos_only": sim_nr451["final_Vu_bos_only"],
            "abs_diff_Vu_susy": abs(sim_main["final_Vu_susy"] - sim_nr451["final_Vu_susy"]),
        },
    }
    return res


# =============================================================================
# MODULE S3: Forward Relative delta_F-CPL Localization, Floors & Flooding No-Go
# =============================================================================

def random_cp_instrument(rng: np.random.Generator, d: int, M: int, rK: int = 2) -> list[list[np.ndarray]]:
    raw = []
    S = np.zeros((d, d), dtype=np.complex128)
    for _ in range(M):
        ks = []
        for _ in range(rK):
            A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
            ks.append(A)
            S += A.conj().T @ A
        raw.append(ks)
    w, V = linalg.eigh(herm(S))
    inv_sqrt = (V * (1.0 / np.sqrt(np.maximum(w, 1e-15)))) @ V.conj().T
    return [[K @ inv_sqrt for K in ks] for ks in raw]


def audit_s3_forward_rcpl() -> dict[str, Any]:
    print("[S3] Forward relative-CPL localization (500 trials), floors & C^3 flooding...")
    rng = np.random.default_rng(SEED + 300)
    res: dict[str, Any] = {}

    # 1. 500-trial random CP-instrument forward localization stress test (including rare-branch probes!)
    n_trials = 500
    violations = 0
    max_ratio_to_bound = 0.0
    min_px_tested = 1.0
    for t in range(n_trials):
        d = int(rng.choice([2, 3, 4]))
        M = int(rng.choice([2, 3]))
        branches = random_cp_instrument(rng, d, M, rK=2)
        Es = [branch_effect(ks) for ks in branches]
        x = 0
        Ex = Es[x]
        dF = generalized_max_ratio(cp_dual(branches[x], np.eye(d) - Ex), Ex)
        if not math.isfinite(dF):
            continue
        tau = float(rng.uniform(0.1, 0.85))
        P_tau = spectral_indicator(Ex, tau)
        # Test both random density matrix and near-kernel rare-branch pure state
        wE, VE = linalg.eigh(Ex)
        if t % 2 == 0:
            v = rng.normal(size=d) + 1j * rng.normal(size=d)
            v /= np.linalg.norm(v)
        else:
            # Rare-branch state weighted strongly toward smallest positive eigenvalue
            v = 1e-3 * VE[:, -1] + VE[:, 0]
            v /= np.linalg.norm(v)
        rho = np.outer(v, v.conj())
        sig = cp_apply(branches[x], rho)
        px = float(np.trace(sig).real)
        if px < 1e-12:
            continue
        min_px_tested = min(min_px_tested, px)
        sig_hat = sig / px
        lhs = trace_norm(sig_hat - P_tau @ sig_hat @ P_tau)
        rhs = 2.0 * math.sqrt(dF / (1.0 - tau))
        if lhs > rhs + 1e-10:
            violations += 1
        if rhs > 1e-12:
            max_ratio_to_bound = max(max_ratio_to_bound, lhs / rhs)
    assert violations == 0, f"Forward localization violated {violations} times!"
    res["localization_stress_test"] = {
        "n_trials": n_trials,
        "violations": violations,
        "max_ratio_lhs_over_rhs": max_ratio_to_bound,
        "min_px_tested": min_px_tested,
    }

    # 2. Weight-independent rank-1 replacer floor: delta_F >= 1 - 1/M across M=2..5 & skewed weights
    replacer_rows = []
    for M in (2, 3, 4, 5):
        d = M + 1
        psi = np.zeros(d, dtype=np.complex128); psi[0] = 1.0
        for w_first in (1.0 / M, 0.9, 0.99, 0.9999):
            ws = [w_first] + [(1.0 - w_first) / (M - 1)] * (M - 1)
            # Rank-1 replacer I_x(rho) = Tr(E_x rho) |psi><psi| with E_x = w_x I_d
            # Exact delta_F = max_x (1 - <psi|E_x|psi>) = max_x (1 - w_x) >= 1 - 1/M!
            dF_exact = max(1.0 - w for w in ws)
            floor = 1.0 - 1.0 / M
            assert dF_exact >= floor - 1e-14
            replacer_rows.append({"M": M, "w_first": w_first, "delta_F": dF_exact, "floor": floor})
    res["rank1_replacer_floor"] = replacer_rows

    # 3. Sharp d < M lower bound: d=2, M=3 trine POVM saturates delta_F = 1 - 2/3 = 1/3 identically!
    trine_vecs = [
        np.array([math.cos(k * math.pi / 3.0), math.sin(k * math.pi / 3.0)], dtype=np.complex128)
        for k in range(3)
    ]
    trine_K = [[math.sqrt(2.0 / 3.0) * np.outer(v, v.conj())] for v in trine_vecs]
    trine_Es = [branch_effect(ks) for ks in trine_K]
    assert np.linalg.norm(sum(trine_Es) - np.eye(2)) < 1e-13
    # Analytic rank-1 support verification on all 3 trine branches (direct operator check + exact eigenbasis):
    trine_ratios: list[float] = []
    for x in range(3):
        A_tr = cp_dual(trine_K[x], np.eye(2) - trine_Es[x])
        assert float(np.linalg.norm(A_tr - (1.0 / 3.0) * trine_Es[x])) < 1e-14
        vx = trine_vecs[x]
        vxp = np.array([-vx[1], vx[0]], dtype=np.complex128)
        assert abs(complex(vxp.conj() @ A_tr @ vxp)) < 1e-15
        assert abs(complex(vxp.conj() @ trine_Es[x] @ vxp)) < 1e-15
        a_supp = float((vx.conj() @ A_tr @ vx).real)
        e_supp = float((vx.conj() @ trine_Es[x] @ vx).real)
        c_tr = certify_loewner_ratio(
            np.diag([a_supp, 0.0]).astype(np.complex128),
            np.diag([e_supp, 0.0]).astype(np.complex128),
            exact_support_mask=np.array([True, False]),
        )
        assert c_tr["status"] == "exact_support_finite"
        trine_ratios.append(float(c_tr["ratio"]))
    trine_dF = _nan_propagating_max(trine_ratios)
    assert abs(trine_dF - 1.0 / 3.0) < 1e-12
    res["trine_d2_M3_saturation"] = {
        "d": 2,
        "M": 3,
        "delta_F": trine_dF,
        "lower_bound_1_minus_d_over_M": 1.0 / 3.0,
    }

    # 4. C^3 cross-branch flooding counterexample scan (eps in [1e-4, 1e-1])
    flooding_rows = []
    eps_scan = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4]
    for eps in eps_scan:
        # Exact C^3 cross-branch flooding witness matching Lean `c3_cross_branch_flooding_nogo`:
        #   E_0 = diag(1, 1, eps^2 / 4), E_1 = diag(0, 0, 1 - eps^2 / 4).
        #   I_0 has exact delta_F = 0; I_1 maps |2> partly to |1> inside P_{1/2}(E_0) = |0><0| + |1><1|
        #   with delta_F(I_1) <= eps/2, driving unnormalized relative error 2/eps -> inf and
        #   normalized trace distance ||sigma_hat_0 - phi_hat_0||_1 = 4/(2 + eps) -> 2 on |2><2|.
        p2 = (eps ** 2) / 4.0
        K0 = [
            np.diag([1.0, 1.0, 0.0]).astype(np.complex128),
            np.array([
                [0.0, 0.0, math.sqrt(p2)],
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0],
            ], dtype=np.complex128),
        ]
        K1 = [
            np.array([
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0],
                [0.0, 0.0, math.sqrt(1.0 - eps / 2.0 - p2)],
            ], dtype=np.complex128),
            np.array([
                [0.0, 0.0, 0.0],
                [0.0, 0.0, math.sqrt(eps / 2.0)],
                [0.0, 0.0, 0.0],
            ], dtype=np.complex128),
        ]
        E0 = branch_effect(K0)
        E1 = branch_effect(K1)
        assert np.linalg.norm(E0 + E1 - np.eye(3)) < 1e-13
        # Exact analytic diagonal supports: E0 has full support [True, True, True],
        # E1 = (1 - p2) |2><2| has exact rank-1 support [False, False, True].
        cF0 = certify_loewner_ratio(
            cp_dual(K0, np.eye(3) - E0), E0, exact_support_mask=np.array([True, True, True])
        )
        cF1 = certify_loewner_ratio(
            cp_dual(K1, np.eye(3) - E1), E1, exact_support_mask=np.array([False, False, True])
        )
        expected_st0 = "ill_conditioned" if (1.0 / p2) > 1e8 else "exact_support_finite"
        assert cF0["status"] == expected_st0 and cF0["mixed_eps_num"] < 1e-15
        assert cF1["status"] == "exact_support_finite" and cF1["mixed_eps_num"] < 1e-15
        dF0, dF1 = cF0["ratio"], cF1["ratio"]
        dF_all = max(dF0, dF1)
        assert dF_all <= eps + 1e-12, f"Flooding dF={dF_all} > eps={eps}"
        # Rare input |2><2|, tau = 1/2
        rho2 = np.diag([0.0, 0.0, 1.0]).astype(np.complex128)
        P0 = spectral_indicator(E0, 0.5)
        sig0 = cp_apply(K0, rho2)
        phi_tot = sig0 + cp_apply(K1, rho2)
        comp0 = P0 @ phi_tot @ P0
        p0 = float(np.trace(sig0).real)
        q0 = float(np.trace(comp0).real)
        unnorm_rel = trace_norm(sig0 - comp0) / p0
        norm_dist = trace_norm(sig0 / p0 - comp0 / q0)
        assert abs(unnorm_rel - 2.0 / eps) < 1e-10
        assert abs(norm_dist - 4.0 / (2.0 + eps)) < 1e-10
        flooding_rows.append({
            "eps": eps,
            "delta_F": dF_all,
            "p0_rare": p0,
            "unnorm_rel_err": unnorm_rel,
            "analytic_unnorm_2_over_eps": 2.0 / eps,
            "norm_trace_dist": norm_dist,
            "analytic_norm_4_over_2_plus_eps": 4.0 / (2.0 + eps),
        })
    # Complete 12-case Loewner ratio regression suite (R2/R5/R6 audit):
    # Case 1: Rare-branch tiny-scale CP instrument K0 = sqrt(1e-13) I2, K1 = sqrt(1-1e-13) I2
    #         True delta_F = 1 - 1e-13; also check exact scale invariance (A,E) -> (cA, cE).
    lam_rare = 1e-13
    K_rare0 = [math.sqrt(lam_rare) * np.eye(2, dtype=np.complex128)]
    K_rare1 = [math.sqrt(1.0 - lam_rare) * np.eye(2, dtype=np.complex128)]
    E_rare0 = branch_effect(K_rare0)
    A_rare0 = cp_dual(K_rare0, np.eye(2, dtype=np.complex128) - E_rare0)
    c_r1 = certify_loewner_ratio(A_rare0, E_rare0, tol=1e-12)
    c_r1_scaled = certify_loewner_ratio(1e10 * A_rare0, 1e10 * E_rare0, tol=1e-12)
    assert c_r1["status"] == "numerical_finite"
    assert abs(c_r1["ratio"] - (1.0 - lam_rare)) < 1e-12
    assert abs(c_r1["ratio"] - c_r1_scaled["ratio"]) < 1e-14
    # Case 2: E = A = 1e-13 I2 -> ratio = 1.0
    c_r2 = certify_loewner_ratio(1e-13 * np.eye(2, dtype=np.complex128), 1e-13 * np.eye(2, dtype=np.complex128), tol=1e-12)
    assert c_r2["status"] == "numerical_finite" and abs(c_r2["ratio"] - 1.0) < 1e-14
    # Case 3: E = 0, A = 1e-13 I2 -> ratio = +inf, certified_infinite (NEVER 0 with residual 0!)
    c_r3 = certify_loewner_ratio(1e-13 * np.eye(2, dtype=np.complex128), np.zeros((2, 2), dtype=np.complex128), tol=1e-12)
    assert math.isinf(c_r3["ratio"]) and c_r3["status"] == "certified_infinite" and abs(c_r3["kernel_leak"] - 1e-13) < 1e-24
    # Case 4: Positive-definite tiny-eigenvalue E = diag(1, 1e-13), A = diag(0, 1e-10) -> true ratio 1000
    #         Default numerical mode MUST NOT falsely certify infinite; returns 'indeterminate_rank'.
    #         Exact full support mask returns ratio 1000 with status 'ill_conditioned'.
    E_r4 = np.diag([1.0, 1e-13]).astype(np.complex128)
    A_r4 = np.diag([0.0, 1e-10]).astype(np.complex128)
    c_r4_num = certify_loewner_ratio(A_r4, E_r4, tol=1e-12)
    c_r4_exact = certify_loewner_ratio(A_r4, E_r4, tol=1e-12, exact_support_mask=np.array([True, True]))
    assert c_r4_num["status"] == "indeterminate_rank" and abs(c_r4_num["ratio"] - 1000.0) < 1e-8
    assert c_r4_exact["status"] == "ill_conditioned" and abs(c_r4_exact["ratio"] - 1000.0) < 1e-8
    # Case 5: Sub-threshold leakage on exact known kernel: E = diag(1, 0), A = diag(0, 1e-13), mask=[True, False]
    #         MUST NOT return 'exact_support_finite' / 'certified_finite'; returns 'indeterminate_kernel' with resid=1e-13.
    E_r5 = np.diag([1.0, 0.0]).astype(np.complex128)
    A_r5 = np.diag([0.0, 1e-13]).astype(np.complex128)
    c_r5 = certify_loewner_ratio(A_r5, E_r5, tol=1e-12, exact_support_mask=np.array([True, False]))
    assert c_r5["status"] == "indeterminate_kernel"
    assert abs(c_r5["loewner_residual"] - 1e-13) < 1e-24 and abs(c_r5["mixed_eps_num"] - 1e-13) < 1e-24
    # Case 6: Known kernel leakage above tol: E = diag(1, 0), A = diag(0, 1e-10)
    #         Exact mask certifies 'certified_infinite'; numerical mode returns +inf with 'indeterminate_unbounded'.
    E_m6 = np.diag([1.0, 0.0]).astype(np.complex128)
    A_m6 = np.diag([0.0, 1e-10]).astype(np.complex128)
    cert_m6_exact = certify_loewner_ratio(A_m6, E_m6, tol=1e-12, exact_support_mask=np.array([True, False]))
    cert_m6_num = certify_loewner_ratio(A_m6, E_m6, tol=1e-12)
    assert math.isinf(cert_m6_exact["ratio"]) and cert_m6_exact["status"] == "certified_infinite"
    assert math.isinf(cert_m6_num["ratio"]) and cert_m6_num["status"] == "indeterminate_unbounded"
    assert math.isinf(generalized_max_ratio(A_m6, E_m6))
    # Case 7: Positive-definite binary Lueders with e = 2^-52 (true delta_F = 1 - 2^-52):
    #         MUST NOT silently drop e into exact_zero and return ~2.22e-16 'numerical_finite'!
    e52 = 2.0 ** (-52)
    E_r7 = np.diag([1.0 - e52, e52]).astype(np.complex128)
    K_r7 = np.diag(np.sqrt([1.0 - e52, e52])).astype(np.complex128)
    A_r7 = K_r7 @ (np.eye(2, dtype=np.complex128) - E_r7) @ K_r7
    c_r7 = certify_loewner_ratio(A_r7, E_r7, tol=1e-12)
    assert c_r7["status"] == "indeterminate_rank" and c_r7["n_unresolved"] == 1
    assert abs(c_r7["ratio"] - (1.0 - e52)) < 1e-12 and c_r7["raw_cond_E"] > 4e15
    # Case 8: Positive-definite E = diag(1, 2^-50), A = diag(0, 2^-25) (true finite ratio = 2^25):
    #         MUST NOT falsely return +inf / 'certified_infinite'!
    E_r8 = np.diag([1.0, 2.0 ** (-50)]).astype(np.complex128)
    A_r8 = np.diag([0.0, 2.0 ** (-25)]).astype(np.complex128)
    c_r8 = certify_loewner_ratio(A_r8, E_r8, tol=1e-12)
    assert c_r8["status"] == "indeterminate_rank" and abs(c_r8["ratio"] - (2.0 ** 25)) < 1e-4
    # Case 9: Exact-support mask with sub-machine-eps kernel leak 2^-54 (true ratio = +inf):
    #         MUST NOT return 'exact_support_finite'; flags 'indeterminate_kernel'.
    E_r9 = np.diag([1.0, 0.0]).astype(np.complex128)
    A_r9 = np.diag([0.0, 2.0 ** (-54)]).astype(np.complex128)
    c_r9 = certify_loewner_ratio(A_r9, E_r9, tol=1e-12, exact_support_mask=np.array([True, False]))
    assert c_r9["status"] == "indeterminate_kernel" and abs(c_r9["kernel_leak"] - (2.0 ** (-54))) < 1e-30
    # Case 10: Exact-support block with det(B) = 2^{-56} > 0 (true ratio = 1, kernel_leak = 0);
    #          float64 eigendecomposition cannot resolve positivity -> MUST return indeterminate_support_rank (NEVER certified_infinite).
    E_r10 = (2.0 ** (-28)) * np.array(
        [[100000001.0, 100010001.0, 0.0], [100010001.0, 100020002.0, 0.0], [0.0, 0.0, 0.0]],
        dtype=np.complex128,
    )
    c_r10 = certify_loewner_ratio(E_r10, E_r10, tol=1e-12, exact_support_mask=np.array([True, True, False]))
    assert c_r10["status"] == "indeterminate_support_rank" and math.isnan(c_r10["ratio"]) and c_r10["kernel_leak"] == 0.0
    # Case 11: Fibonacci det = 2^{-56} exact-support block (true ratio = 1, kernel_leak = 0) -> indeterminate_support_rank.
    E_r11 = (2.0 ** (-28)) * np.array(
        [[63245986.0, 102334155.0, 0.0], [102334155.0, 165580141.0, 0.0], [0.0, 0.0, 0.0]],
        dtype=np.complex128,
    )
    c_r11 = certify_loewner_ratio(E_r11, E_r11, tol=1e-12, exact_support_mask=np.array([True, True, False]))
    assert c_r11["status"] == "indeterminate_support_rank" and math.isnan(c_r11["ratio"]) and c_r11["kernel_leak"] == 0.0
    # Case 12: Scalar wrapper `generalized_max_ratio` must NOT discard indeterminate_kernel into 0.0 (returns NaN).
    w_r12 = generalized_max_ratio(A_r9, E_r9, tol=1e-12, exact_support_mask=np.array([True, False]))
    assert math.isnan(w_r12)
    # Case 13 (R10): Exact-support scale invariance at 1e-50, sub-threshold leak 2^-50 at exp_A-exp_E=500, and leak_tol=0.
    c_r13_scale = certify_loewner_ratio(
        1e-50 * np.diag([0.0, 1.0]).astype(np.complex128),
        1e-50 * np.diag([1.0, 0.0]).astype(np.complex128),
        exact_support_mask=np.array([True, False]),
    )
    assert c_r13_scale["status"] == "certified_infinite" and math.isinf(c_r13_scale["ratio"])
    c_r13_sub = certify_loewner_ratio(
        np.diag([math.ldexp(1.0, 500), math.ldexp(1.0, -50)]).astype(np.complex128),
        np.diag([1.0, 0.0]).astype(np.complex128),
        exact_support_mask=np.array([True, False]),
    )
    assert c_r13_sub["status"] == "indeterminate_kernel"
    c_r13_zero_tol = certify_loewner_ratio(
        np.diag([0.0, math.ldexp(1.0, -520)]).astype(np.complex128),
        np.diag([1.0, 0.0]).astype(np.complex128),
        leak_tol=0.0,
        exact_support_mask=np.array([True, False]),
    )
    assert c_r13_zero_tol["status"] == "certified_infinite" and math.isinf(c_r13_zero_tol["ratio"])
    # Case 14 (R10): Overflow/underflow safety (2^1030 -> overflow_infinite, 2^-1100 -> indeterminate_underflow/NaN, herm near DBL_MAX).
    c_r14_ovf = certify_loewner_ratio(
        np.eye(2, dtype=np.complex128), math.ldexp(1.0, -1030) * np.eye(2, dtype=np.complex128)
    )
    assert c_r14_ovf["status"] == "overflow_infinite" and math.isinf(c_r14_ovf["ratio"])
    c_r14_uf = certify_loewner_ratio(
        math.ldexp(1.0, -1000) * np.eye(2, dtype=np.complex128),
        math.ldexp(1.0, 100) * np.eye(2, dtype=np.complex128),
    )
    assert c_r14_uf["status"] == "indeterminate_underflow"
    assert math.isnan(generalized_max_ratio(
        math.ldexp(1.0, -1000) * np.eye(2, dtype=np.complex128),
        math.ldexp(1.0, 100) * np.eye(2, dtype=np.complex128),
    ))
    H_big_c = herm(np.array([[1.5e308, 1.5e308 + 1.5e308j], [1.5e308 - 1.5e308j, 1.5e308]], dtype=np.complex128))
    assert bool(np.all(np.isfinite(H_big_c)))
    # Case 15 (R10): Indefinite traceless Hermitian scale invariance (2^-300 * sigma_x vs 2^-300 I_2 -> 1.0).
    c_r15_indef = certify_loewner_ratio(
        math.ldexp(1.0, -300) * np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128),
        math.ldexp(1.0, -300) * np.eye(2, dtype=np.complex128),
    )
    assert c_r15_indef["status"] == "numerical_finite" and abs(c_r15_indef["ratio"] - 1.0) < 1e-14
    # Case 16 (R11, Ref 1 §4 App B & Ref 2 §2): Exact-support common-scale invariance across s = 2^k,
    # k in {0, 200, 201, 800, 1023}: kernel entry s * 2^-1074 MUST survive global pre-scaling.
    w_r16 = math.ldexp(1.0, -1074)
    mask_r16 = np.array([True, False], dtype=bool)
    r16_k201_def = None
    r16_k201_zero = None
    for k_r16 in (0, 200, 201, 800, 1023):
        s_r16 = math.ldexp(1.0, k_r16)
        E_r16 = np.diag([s_r16, 0.0]).astype(np.complex128)
        A_r16 = np.diag([s_r16, s_r16 * w_r16]).astype(np.complex128)
        c_def = certify_loewner_ratio(A_r16, E_r16, exact_support_mask=mask_r16, leak_tol=None)
        c_z = certify_loewner_ratio(A_r16, E_r16, exact_support_mask=mask_r16, leak_tol=0.0)
        assert c_def["status"] == "indeterminate_kernel" and c_def["kernel_leak"] == s_r16 * w_r16
        assert c_def["loewner_residual"] >= s_r16 * w_r16
        assert math.isnan(generalized_max_ratio(A_r16, E_r16, exact_support_mask=mask_r16, strict_status=True))
        assert c_z["status"] == "certified_infinite" and math.isinf(c_z["ratio"]) and c_z["kernel_leak"] == s_r16 * w_r16
        assert math.isinf(generalized_max_ratio(A_r16, E_r16, exact_support_mask=mask_r16, leak_tol=0.0, strict_status=True))
        if k_r16 == 201:
            r16_k201_def = c_def
            r16_k201_zero = c_z
    # R12 (Ref 1 §3 & Ref 2 §2): Coexisting near-DBL_MAX L=2^1022 and min-subnormal w=2^-1074
    # across s in {1, 2}, real & complex dtypes, and both default & zero leak_tol (8 cases).
    L_r16 = math.ldexp(1.0, 1022)
    for s_co in (1.0, 2.0):
        for dt_co in (np.float64, np.complex128):
            E_co = np.diag([s_co * L_r16, 0.0]).astype(dt_co)
            A_co = np.diag([s_co * L_r16, s_co * w_r16]).astype(dt_co)
            c_co_def = certify_loewner_ratio(A_co, E_co, exact_support_mask=mask_r16, leak_tol=None)
            c_co_z = certify_loewner_ratio(A_co, E_co, exact_support_mask=mask_r16, leak_tol=0.0)
            assert c_co_def["status"] == "indeterminate_kernel" and c_co_def["kernel_leak"] == s_co * w_r16
            assert c_co_def["loewner_residual"] >= s_co * w_r16
            assert math.isnan(generalized_max_ratio(A_co, E_co, exact_support_mask=mask_r16, strict_status=True))
            assert c_co_z["status"] == "certified_infinite" and math.isinf(c_co_z["ratio"]) and c_co_z["kernel_leak"] == s_co * w_r16
            assert math.isinf(generalized_max_ratio(A_co, E_co, exact_support_mask=mask_r16, leak_tol=0.0, strict_status=True))
    assert r16_k201_def is not None and r16_k201_zero is not None
    res["loewner_certification_regression_suite"] = {
        "n_cases": 16,
        "case1_rare_branch_ratio": c_r1["ratio"],
        "case1_status": c_r1["status"],
        "case1_scale_invariance_err": abs(c_r1["ratio"] - c_r1_scaled["ratio"]),
        "case2_tiny_equal_ratio": c_r2["ratio"],
        "case2_status": c_r2["status"],
        "case3_zero_E_pos_A_infinite": math.isinf(c_r3["ratio"]),
        "case3_status": c_r3["status"],
        "case4_tiny_pd_num_ratio": c_r4_num["ratio"],
        "case4_tiny_pd_num_status": c_r4_num["status"],
        "case4_tiny_pd_exact_ratio": c_r4_exact["ratio"],
        "case4_tiny_pd_exact_status": c_r4_exact["status"],
        "case5_subthresh_exact_kernel_status": c_r5["status"],
        "case5_subthresh_mixed_eps_num": c_r5["mixed_eps_num"],
        "case6_exact_kernel_leak_1e10_status": cert_m6_exact["status"],
        "case6_num_kernel_leak_1e10_status": cert_m6_num["status"],
        "case7_lueders_2m52_ratio": c_r7["ratio"],
        "case7_lueders_2m52_status": c_r7["status"],
        "case7_lueders_2m52_raw_cond": c_r7["raw_cond_E"],
        "case8_tiny_pd_2m50_ratio": c_r8["ratio"],
        "case8_tiny_pd_2m50_status": c_r8["status"],
        "case9_exact_kernel_2m54_status": c_r9["status"],
        "case9_exact_kernel_2m54_leak": c_r9["kernel_leak"],
        "case10_exact_support_det2m56_status": c_r10["status"],
        "case10_exact_support_det2m56_is_nan": bool(math.isnan(c_r10["ratio"])),
        "case11_fib_det2m56_status": c_r11["status"],
        "case11_fib_det2m56_is_nan": bool(math.isnan(c_r11["ratio"])),
        "case12_wrapper_indeterminate_is_nan": bool(math.isnan(w_r12)),
        "case13_exact_support_1e50_status": c_r13_scale["status"],
        "case14_overflow_2p1030_status": c_r14_ovf["status"],
        "case14_underflow_2m1100_status": c_r14_uf["status"],
        "case15_indefinite_2m300_ratio": c_r15_indef["ratio"],
        "case16_scale2p201_def_status": r16_k201_def["status"],
        "case16_scale2p201_def_leak": r16_k201_def["kernel_leak"],
        "case16_scale2p201_zero_tol_status": r16_k201_zero["status"],
    }
    res["c3_flooding_counterexample"] = flooding_rows
    return res


# =============================================================================
# MODULE S4: Bidirectional Relative-CPL Rigidity, Full-Rank & Universal d=M Collapse
# =============================================================================

def audit_instrument_bidir(
    branches: list[list[np.ndarray]],
    d: int,
    strict_status: bool = False,
) -> dict[str, Any]:
    """Label-order-invariant bidirectional Loewner audit propagating NaN on indeterminate branches."""
    M = len(branches)
    if M == 0:
        return {
            "delta_F": float("nan"),
            "delta_B": float("nan"),
            "statuses_F": [],
            "statuses_B": [],
            "has_indeterminate": True,
        }
    Es = [branch_effect(ks) for ks in branches]
    I_d = np.eye(d, dtype=np.complex128)
    zero_d = np.zeros((d, d), dtype=np.complex128)
    fwd_certs = [certify_loewner_ratio(cp_dual(branches[x], I_d - Es[x]), Es[x]) for x in range(M)]
    bwd_certs = [
        certify_loewner_ratio(
            sum((cp_dual(branches[y], Es[x]) for y in range(M) if y != x), zero_d.copy()),
            Es[x],
        )
        for x in range(M)
    ]

    def _agg(certs: list[dict[str, Any]]) -> tuple[float, list[str], bool]:
        statuses = [str(c["status"]) for c in certs]
        has_ind = any(s.startswith("indeterminate") for s in statuses)
        vals: list[float] = []
        for c, s in zip(certs, statuses):
            if s in ("indeterminate_kernel", "indeterminate_support_rank", "indeterminate_underflow", "indeterminate_nonfinite") or (
                strict_status and s.startswith("indeterminate")
            ):
                vals.append(float("nan"))
            else:
                vals.append(float(c["ratio"]))
        return _nan_propagating_max(vals), statuses, has_ind

    dF, st_F, ind_F = _agg(fwd_certs)
    dB, st_B, ind_B = _agg(bwd_certs)
    return {
        "delta_F": dF,
        "delta_B": dB,
        "statuses_F": st_F,
        "statuses_B": st_B,
        "has_indeterminate": bool(ind_F or ind_B),
    }


def build_d_eq_M_plus_1_family(M: int, theta: float) -> list[list[np.ndarray]]:
    """
    Explicit continuous non-PVM M-outcome CP instrument on C^{M+1} (d = M + 1)
    achieving exact bidirectional relative CPL:
      delta_F = delta_B = ((M - 1) / M) * sin^2(theta) -> 0 as theta -> 0.
    Effects: E_x = |x><x| + (1/M) |M><M|  (x = 0..M-1), sum_x E_x = I_{M+1} (all rank 2).
    Two-Kraus realization per branch:
      K_{x,0} = |x><x|,  K_{x,1} = (1/sqrt(M)) (cos(theta)|x> + sin(theta)|M>) <M|.
    """
    d = M + 1
    branches = []
    c, s = math.cos(theta), math.sin(theta)
    inv_sM = 1.0 / math.sqrt(M)
    for x in range(M):
        K0 = np.zeros((d, d), dtype=np.complex128)
        K0[x, x] = 1.0
        K1 = np.zeros((d, d), dtype=np.complex128)
        K1[x, M] = inv_sM * c
        K1[M, M] = inv_sM * s
        branches.append([K0, K1])
    return branches


def audit_s4_bidirectional_rigidity() -> dict[str, Any]:
    print("[S4] Bidirectional rigidity, 2*sqrt(2) saturation, full-rank & universal d=M collapse...")
    rng = np.random.default_rng(SEED + 400)
    res: dict[str, Any] = {}

    # 1. C^3 continuous family (M=2, d=3): exact 2*sqrt(2) saturation, rare-branch uniformity & tau tradeoff
    theta_scan = [0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7]
    sat_rows = []
    for th in theta_scan:
        branches = build_d_eq_M_plus_1_family(2, th)
        bi = audit_instrument_bidir(branches, d=3)
        delta_exact = 0.5 * (math.sin(th) ** 2)
        assert abs(bi["delta_F"] - delta_exact) < 1e-12
        assert abs(bi["delta_B"] - delta_exact) < 1e-12
        # Evaluate on rare state |2><2| (index M=2), strict spectral indicator P_0 = 1_{(0.5, inf)}(E_0) = |0><0|
        E0 = branch_effect(branches[0])
        P0 = spectral_indicator(E0, 0.5)
        rho_rare = np.diag([0.0, 0.0, 1.0]).astype(np.complex128)
        sig0 = cp_apply(branches[0], rho_rare)
        phi_tot = sig0 + cp_apply(branches[1], rho_rare)
        comp0 = P0 @ phi_tot @ P0
        p0 = float(np.trace(sig0).real)
        q0 = float(np.trace(comp0).real)
        norm_dist = trace_norm(sig0 / p0 - comp0 / q0)
        leading_bound = 2.0 * math.sqrt(2.0 * bi["delta_F"])
        full_bound = leading_bound + 2.0 * bi["delta_B"] + 2.0 * max(bi["delta_F"], bi["delta_B"])
        assert abs(norm_dist - leading_bound) < 1e-12
        assert norm_dist <= full_bound + 1e-12
        sat_rows.append({
            "theta": th,
            "delta_F": bi["delta_F"],
            "delta_B": bi["delta_B"],
            "norm_trace_dist": norm_dist,
            "leading_2sqrt2_bound": leading_bound,
            "full_rigidity_bound": full_bound,
            "saturation_ratio": norm_dist / leading_bound,
        })

    # Rare-branch uniformity scan over w in [0.5, 1e-6] at theta = 0.1
    branches_01 = build_d_eq_M_plus_1_family(2, 0.1)
    bi_01 = audit_instrument_bidir(branches_01, d=3)
    E0_01 = branch_effect(branches_01[0])
    P0_01 = spectral_indicator(E0_01, 0.5)
    rare_rows = []
    for w_val in [0.5, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]:
        # State rho = (1 - 2w) |1><1| + 2w |2><2| has p_0 = w!
        rho_w = np.diag([0.0, 1.0 - 2.0 * w_val, 2.0 * w_val]).astype(np.complex128)
        sig0 = cp_apply(branches_01[0], rho_w)
        phi_tot = sig0 + cp_apply(branches_01[1], rho_w)
        comp0 = P0_01 @ phi_tot @ P0_01
        p0 = float(np.trace(sig0).real)
        q0 = float(np.trace(comp0).real)
        dist = trace_norm(sig0 / p0 - comp0 / q0)
        bnd = 2.0 * math.sqrt(2.0 * bi_01["delta_F"]) + 2.0 * bi_01["delta_B"] + 2.0 * max(bi_01["delta_F"], bi_01["delta_B"])
        assert abs(p0 - w_val) < 1e-14
        assert dist <= bnd + 1e-12
        rare_rows.append({"p0": p0, "norm_trace_dist": dist, "uniform_bound": bnd})

    # Optimal-tau tradeoff curve at delta_F = 1e-3, delta_B = 1e-4
    tau_grid = np.linspace(0.05, 0.95, 37)
    dF_t, dB_t = 1e-3, 1e-4
    tau_bound = [
        2.0 * math.sqrt(dF_t / (1.0 - tv)) + dB_t / tv + max(dF_t / (1.0 - tv), dB_t / tv)
        for tv in tau_grid
    ]
    res["c3_saturation_and_uniformity"] = {
        "theta_saturation": sat_rows,
        "rare_branch_uniformity": rare_rows,
        "tau_tradeoff": {
            "delta_F": dF_t,
            "delta_B": dB_t,
            "tau_grid": [float(x) for x in tau_grid],
            "bound_curve": tau_bound,
            "tau_opt": float(tau_grid[int(np.argmin(tau_bound))]),
            "min_bound": float(min(tau_bound)),
        },
    }

    # 2. Universal Full-Rank Effect Obstruction across (d, M) in {(3,3), (4,3), (4,4)}
    full_rank_audit = {}
    for (d, M) in [(3, 3), (4, 3), (4, 4)]:
        viol_fr = 0
        min_sum = float("inf")
        min_eta_margin = float("inf")
        for _ in range(120):
            branches = random_cp_instrument(rng, d, M, rK=2)
            Es = [branch_effect(ks) for ks in branches]
            bi = audit_instrument_bidir(branches, d)
            w0, V0 = linalg.eigh(Es[0])
            lam = float(w0[0])
            if lam > 1e-4 and lam < 1.0 - 1e-4:
                min_sum = min(min_sum, bi["delta_F"] + bi["delta_B"])
                if bi["delta_F"] + bi["delta_B"] < 1.0 - 1e-9:
                    viol_fr += 1
                u = V0[:, 0]
                num = float(np.vdot(u, sum(cp_dual(branches[z], Es[0]) for z in range(1, M)) @ u).real)
                den = float(np.vdot(u, sum(cp_dual(branches[z], Es[0]) for z in range(M)) @ u).real)
                eta_u = num / den
                floor_u = (1.0 - lam) / (2.0 - lam)
                min_eta_margin = min(min_eta_margin, eta_u - floor_u)
                if eta_u < floor_u - 1e-9:
                    viol_fr += 1
        assert viol_fr == 0
        assert min_sum >= 1.0 - 1e-9
        full_rank_audit[f"d{d}_M{M}"] = {
            "d": d,
            "M": M,
            "violations": viol_fr,
            "min_dF_plus_dB": min_sum,
            "min_eta_B_minus_floor": min_eta_margin,
        }
    res["universal_full_rank_obstruction"] = full_rank_audit

    # 3. Universal d = M Bidirectional Collapse across (2,2),(3,3),(4,4),(5,5)
    #    covering ALL finite-(delta_F, delta_B) non-PVM families:
    #      (A) Non-commuting full-rank Lueders + unitary-rotated instruments
    #      (B) Block-kernel-invariant non-commuting rank-(1,...,1,2,2) instruments
    #      (C) Support-overlapping commuting non-PVM (including rank-(1,2,2), cyclic, triangular)
    #      (D) Near-frontier unbalanced block-mixed non-PVM instruments
    def sample_d_eq_M_adversarial(M_loc: int, fam: int) -> list[list[np.ndarray]]:
        d_loc = M_loc
        if fam == 0:
            # (A) Full-rank non-commuting near-PVM + unitary post-rotation
            alpha = float(10.0 ** rng.uniform(-2.0, -0.15))
            raw_E = []
            for x in range(M_loc):
                Px = np.zeros((d_loc, d_loc), dtype=np.complex128)
                Px[x, x] = 1.0
                A = rng.normal(size=(d_loc, d_loc)) + 1j * rng.normal(size=(d_loc, d_loc))
                Rx = herm(A @ A.conj().T)
                Rx /= float(np.trace(Rx).real)
                raw_E.append((1.0 - alpha) * Px + alpha * Rx)
            S = sum(raw_E)
            wS, VS = linalg.eigh(herm(S))
            inv_s = (VS * (1.0 / np.sqrt(wS))) @ VS.conj().T
            Es_loc = [herm(inv_s @ E @ inv_s) for E in raw_E]
            eta = float(rng.uniform(0.0, 0.35))
            br = []
            for Ex in Es_loc:
                wE, VE = linalg.eigh(Ex)
                sqE = (VE * np.sqrt(np.maximum(wE, 0.0))) @ VE.conj().T
                H_r = rng.normal(size=(d_loc, d_loc)) + 1j * rng.normal(size=(d_loc, d_loc))
                U_r = linalg.expm(1j * eta * herm(H_r) / d_loc)
                br.append([U_r @ sqE])
            return br
        elif fam == 1:
            # (B) Block-kernel-invariant rank-(1,...,1,2,2): sharp on first M-2 dims, non-commuting non-PVM on last 2 dims
            br = []
            for x in range(M_loc - 2):
                Px = np.zeros((d_loc, d_loc), dtype=np.complex128)
                Px[x, x] = 1.0
                br.append([Px])
            # Non-commuting 2-outcome full-rank non-PVM on C^2 subspace (indices M-2, M-1)
            th = float(rng.uniform(0.05, 1.4))
            lam = float(rng.uniform(0.02, 0.48))
            U2 = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]], dtype=np.complex128)
            E2_0 = U2 @ np.diag([1.0 - lam, lam]) @ U2.conj().T
            E2_1 = np.eye(2, dtype=np.complex128) - E2_0
            eta = float(rng.uniform(0.0, 0.4))
            for E2 in (E2_0, E2_1):
                w2, V2 = linalg.eigh(herm(E2))
                sq2 = (V2 * np.sqrt(np.maximum(w2, 0.0))) @ V2.conj().T
                H2 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
                R2 = linalg.expm(1j * eta * herm(H2))
                K = np.zeros((d_loc, d_loc), dtype=np.complex128)
                K[d_loc - 2:, d_loc - 2:] = R2 @ sq2
                br.append([K])
            return br
        elif fam == 2:
            # (C) Commuting diagonal non-PVM with exact rank >= 2 support overlap (probes exact frontier!)
            # Pick a random block size r_blk in [2, M_loc] with positive overlap on r_blk coordinates
            r_blk = int(rng.integers(2, M_loc + 1))
            W = np.zeros((M_loc, d_loc), dtype=np.float64)
            # First M_loc - r_blk are sharp rank-1
            for x in range(M_loc - r_blk):
                W[x, x] = 1.0
            # Remaining r_blk x r_blk columns: Dirichlet columns (strictly positive on block => rank r_blk >= 2!)
            alpha_dir = float(10.0 ** rng.uniform(-1.5, 0.3))
            for col in range(M_loc - r_blk, d_loc):
                p_col = rng.dirichlet(np.full(r_blk, alpha_dir))
                p_col = np.maximum(p_col, 1e-4)
                p_col /= np.sum(p_col)
                W[M_loc - r_blk:, col] = p_col
            return [[np.diag(np.sqrt(W[x])).astype(np.complex128)] for x in range(M_loc)]
        else:
            # (D) Asymmetric near-frontier rank-(1,...,1,2,2) family on the final 2D block
            #     with E_a = diag(1 - eps, lam), E_b = diag(eps, 1 - lam) and Kraus maps
            #     |i1> -> |i0> (branch a) and |i0> -> |i1> (branch b), yielding
            #     delta_F = max(eps, lam) and delta_B = 1 - min(eps, lam) near delta_F + delta_B = 1.
            br = []
            for x in range(M_loc - 2):
                Px = np.zeros((d_loc, d_loc), dtype=np.complex128)
                Px[x, x] = 1.0
                br.append([Px])
            eps_c = float(rng.uniform(0.01, 0.48))
            lam_c = float(rng.uniform(0.01, 0.48))
            i0, i1 = d_loc - 2, d_loc - 1
            Ka0 = np.zeros((d_loc, d_loc), dtype=np.complex128); Ka0[i0, i0] = math.sqrt(1.0 - eps_c)
            Ka1 = np.zeros((d_loc, d_loc), dtype=np.complex128); Ka1[i0, i1] = math.sqrt(lam_c)
            Kb0 = np.zeros((d_loc, d_loc), dtype=np.complex128); Kb0[i1, i0] = math.sqrt(eps_c)
            Kb1 = np.zeros((d_loc, d_loc), dtype=np.complex128); Kb1[i1, i1] = math.sqrt(1.0 - lam_c)
            # Apply a tiny random unitary tilt on the 2x2 block in half the samples for non-commuting near-frontier points
            if rng.random() < 0.5:
                ang = float(rng.uniform(0.0, 0.25))
                U2 = np.eye(d_loc, dtype=np.complex128)
                U2[i0, i0] = math.cos(ang); U2[i0, i1] = -math.sin(ang)
                U2[i1, i0] = math.sin(ang); U2[i1, i1] = math.cos(ang)
                br.append([U2 @ Ka0, U2 @ Ka1])
                br.append([U2 @ Kb0, U2 @ Kb1])
            else:
                br.append([Ka0, Ka1])
                br.append([Kb0, Kb1])
            return br

    collapse_audit = {}
    scatter_points: dict[str, list[list[float]]] = {}
    for M_loc in (2, 3, 4, 5):
        d_loc = M_loc
        n_tested = 0
        n_finite = 0
        viol_add = 0
        viol_lin = 0
        viol_quad = 0
        min_dF_plus_dB = float("inf")
        min_M_dF_plus_dB = float("inf")
        min_quad_margin = float("inf")
        pts = []
        for fam in range(4):
            for _ in range(250):
                br = sample_d_eq_M_adversarial(M_loc, fam)
                bi = audit_instrument_bidir(br, d_loc)
                dF_v, dB_v = bi["delta_F"], bi["delta_B"]
                n_tested += 1
                if math.isfinite(dF_v) and math.isfinite(dB_v):
                    n_finite += 1
                    val_add = dF_v + dB_v
                    min_dF_plus_dB = min(min_dF_plus_dB, val_add)
                    if val_add < 1.0 - 1e-8:
                        viol_add += 1
                    val_lin = M_loc * dF_v + dB_v
                    min_M_dF_plus_dB = min(min_M_dF_plus_dB, val_lin)
                    if val_lin < 1.0 - 1e-8:
                        viol_lin += 1
                    if dF_v < 1.0 / (M_loc - 1.0) - 1e-9:
                        rhs_q = (1.0 - dF_v) * (1.0 - (M_loc - 1.0) * dF_v)
                        min_quad_margin = min(min_quad_margin, dB_v - rhs_q)
                        if dB_v < rhs_q - 1e-8:
                            viol_quad += 1
                    if len(pts) < 220 and dF_v <= 1.05 and dB_v <= 1.35:
                        if fam == 3 or len(pts) < 120:
                            pts.append([dF_v, dB_v])
        assert n_finite >= 800, f"Too few finite trials for M={M_loc}: {n_finite}"
        assert viol_add == 0 and viol_lin == 0 and viol_quad == 0
        assert math.isfinite(min_dF_plus_dB) and min_dF_plus_dB >= 1.0 - 1e-8
        assert math.isfinite(min_M_dF_plus_dB) and min_M_dF_plus_dB >= 1.0 - 1e-8
        collapse_audit[f"d{d_loc}_M{M_loc}"] = {
            "d": d_loc,
            "M": M_loc,
            "n_trials": n_tested,
            "n_finite_trials": n_finite,
            "violations_additive": viol_add,
            "violations_linear": viol_lin,
            "violations_quadratic": viol_quad,
            "min_dF_plus_dB": float(min_dF_plus_dB),
            "min_M_dF_plus_dB": float(min_M_dF_plus_dB),
            "min_quad_margin": float(min_quad_margin) if math.isfinite(min_quad_margin) else 0.0,
        }
        scatter_points[f"M{M_loc}"] = pts

    # Exact analytical saturation family for Theorem 2(c) (delta_F + delta_B = 1 identically on d = M):
    # E_0 = |0><0| + lam |1><1|, E_1 = (1-lam)|1><1|, E_x = |x><x| (x >= 2), with
    # K_{0,0}=|0><0|, K_{0,1}=sqrt(lam)|0><1|, K_{1,0}=sqrt(1-lam)|1><1|, K_{x,0}=|x><x| => delta_F=lam, delta_B=1-lam!
    exact_d_eq_M_sat: dict[str, list[dict[str, float]]] = {}
    for M_loc in (2, 3, 4, 5, 6):
        d_loc = M_loc
        I_loc = np.eye(d_loc, dtype=np.complex128)
        sat_list = []
        for lam in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
            K0_a = np.zeros((d_loc, d_loc), dtype=np.complex128); K0_a[0, 0] = 1.0
            K0_b = np.zeros((d_loc, d_loc), dtype=np.complex128); K0_b[0, 1] = math.sqrt(lam)
            K1_a = np.zeros((d_loc, d_loc), dtype=np.complex128); K1_a[1, 1] = math.sqrt(1.0 - lam)
            br_sat = [[K0_a, K0_b], [K1_a]]
            for x in range(2, M_loc):
                Kx = np.zeros((d_loc, d_loc), dtype=np.complex128); Kx[x, x] = 1.0
                br_sat.append([Kx])
            Es_sat = [branch_effect(ks) for ks in br_sat]
            assert np.linalg.norm(sum(Es_sat) - I_loc) < 1e-14
            dF_s, dB_s = 0.0, 0.0
            for x in range(M_loc):
                mask = np.zeros(d_loc, dtype=bool)
                if x == 0:
                    mask[0] = True; mask[1] = True
                elif x == 1:
                    mask[1] = True
                else:
                    mask[x] = True
                cF = certify_loewner_ratio(cp_dual(br_sat[x], I_loc - Es_sat[x]), Es_sat[x], exact_support_mask=mask)
                cB = certify_loewner_ratio(
                    sum(cp_dual(br_sat[y], Es_sat[x]) for y in range(M_loc) if y != x),
                    Es_sat[x],
                    exact_support_mask=mask,
                )
                assert cF["status"] == "exact_support_finite" and cB["status"] == "exact_support_finite"
                dF_s = max(dF_s, cF["ratio"])
                dB_s = max(dB_s, cB["ratio"])
            assert abs(dF_s - lam) < 1e-13
            assert abs(dB_s - (1.0 - lam)) < 1e-13
            assert abs((dF_s + dB_s) - 1.0) < 1e-13
            sat_list.append({"lambda": lam, "delta_F": dF_s, "delta_B": dB_s, "sum": dF_s + dB_s})
        exact_d_eq_M_sat[f"d{d_loc}_M{M_loc}"] = sat_list

    # M3 Discontinuity at PVMs vs. Continuity of Floor-Restricted Defects:
    # Depolarized sharp PVM E_x(eps) = (1 - eps)|x><x| + (eps/3) I_3 (d=M=3, Lueders K_x = sqrt(E_x)):
    # Uniform delta_F(eps) = delta_B(eps) = 1 - eps/3 -> 1 (jump from 0 at eps=0 to 1 as eps->0+),
    # whereas floor-restricted delta_reg(eps; p_min) = O(eps / p_min) -> 0 continuously!
    pvm_discont_rows = []
    I3_d = np.eye(3, dtype=np.complex128)
    for eps_d in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
        br_dep = []
        Es_dep_p = []
        for x in range(3):
            diag_e = np.full(3, eps_d / 3.0)
            diag_e[x] = 1.0 - 2.0 * eps_d / 3.0
            Ex = np.diag(diag_e).astype(np.complex128)
            Es_dep_p.append(Ex)
            br_dep.append([np.diag(np.sqrt(diag_e)).astype(np.complex128)])
        A0_bar = cp_dual(br_dep[0], I3_d - Es_dep_p[0])
        dF_unif = generalized_max_ratio(A0_bar, Es_dep_p[0])
        dF_p01 = floor_regularized_loewner_ratio(A0_bar, Es_dep_p[0], p_min=0.1)
        dF_p001 = floor_regularized_loewner_ratio(A0_bar, Es_dep_p[0], p_min=0.01)
        assert abs(dF_unif - (1.0 - eps_d / 3.0)) < 1e-12
        assert dF_p01 < 1.1 * (2.0 * eps_d / (3.0 * 0.1)) + 1e-10
        pvm_discont_rows.append({
            "eps": eps_d,
            "uniform_delta_F": dF_unif,
            "uniform_delta_F_plus_delta_B": 2.0 * dF_unif,
            "floor_reg_delta_F_pmin_0p1": dF_p01,
            "floor_reg_delta_F_pmin_0p01": dF_p001,
        })

    # Regression suite for doubly scale-normalized floor_regularized_loewner_ratio:
    # (A) common rescaling s = 1e-13 (exact ratio 0.5),
    # (B) non-empty boundary p_min == lambda_max(E) (exact ratios 0.25 and 0.20),
    # (C) strictly infeasible p_min > lambda_max(E) (returns NaN).
    s_fl = 1e-13
    E_fl_a = s_fl * np.diag([1.0, 0.0]).astype(np.complex128)
    c_fl_a = certify_floor_regularized_loewner_ratio(0.5 * E_fl_a, E_fl_a, 0.5 * s_fl)
    assert abs(c_fl_a["ratio"] - 0.5) < 1e-12 and c_fl_a["rel_gap"] < 1e-11
    c_fl_b1 = certify_floor_regularized_loewner_ratio(
        np.diag([0.2, 0.0]).astype(np.complex128), np.diag([0.8, 0.2]).astype(np.complex128), 0.8
    )
    c_fl_b2 = certify_floor_regularized_loewner_ratio(
        np.diag([0.1, 0.0]).astype(np.complex128), np.diag([0.5, 0.25]).astype(np.complex128), 0.5
    )
    assert abs(c_fl_b1["ratio"] - 0.25) < 1e-13 and c_fl_b1["status"] == "boundary_max_eigenspace"
    assert abs(c_fl_b2["ratio"] - 0.20) < 1e-13 and c_fl_b2["status"] == "boundary_max_eigenspace"
    c_fl_c = certify_floor_regularized_loewner_ratio(
        np.diag([0.2, 0.0]).astype(np.complex128), np.diag([0.8, 0.2]).astype(np.complex128), 0.9
    )
    assert math.isnan(c_fl_c["ratio"]) and c_fl_c["status"] == "infeasible"
    # (D) Near-degenerate boundary & strict feasibility regressions (Ref 1 & Ref 2 R5 audits):
    #     E1 = diag(1, 1 - 2^{-42}, 0), A1 = diag(0, 1 - 2^{-42}, 0) at p in {1, 1 - 2^{-48}, 1 + 2^{-49}};
    #     E2 = diag(1/2, (1 - 2^{-42})/2, 0), A2 = diag(1/4, (1 - 2^{-42})/2, 0) at p in {1/2, (1 + 2^{-48})/2};
    #     plus unitary-rotated non-diagonal check on E2.
    d0_fl = 2.0 ** (-42)
    E_nd1 = np.diag([1.0, 1.0 - d0_fl, 0.0]).astype(np.complex128)
    A_nd1 = np.diag([0.0, 1.0 - d0_fl, 0.0]).astype(np.complex128)
    c_nd1_eq = certify_floor_regularized_loewner_ratio(A_nd1, E_nd1, 1.0)
    c_nd1_in = certify_floor_regularized_loewner_ratio(A_nd1, E_nd1, 1.0 - 2.0 ** (-48))
    c_nd1_inf = certify_floor_regularized_loewner_ratio(A_nd1, E_nd1, 1.0 + 2.0 ** (-49))
    assert c_nd1_eq["status"] == "indeterminate_boundary" and c_nd1_eq["primal_lb"] == 0.0 and c_nd1_eq["rel_gap"] > 0.5
    assert (
        c_nd1_in["status"] == "indeterminate_boundary"
        and abs(c_nd1_in["primal_lb"] - (1.0 - d0_fl) / (64.0 * (1.0 - 2.0 ** (-48)))) < 1e-12
        and c_nd1_in["dual_ub"] >= c_nd1_in["primal_lb"]
        and c_nd1_in["rel_gap"] > 0.5
    )
    assert c_nd1_inf["status"] == "infeasible" and math.isnan(c_nd1_inf["ratio"])
    b_nd2 = (1.0 - d0_fl) * 0.5
    E_nd2 = np.diag([0.5, b_nd2, 0.0]).astype(np.complex128)
    A_nd2 = np.diag([0.25, b_nd2, 0.0]).astype(np.complex128)
    c_nd2_eq = certify_floor_regularized_loewner_ratio(A_nd2, E_nd2, 0.5)
    c_nd2_inf = certify_floor_regularized_loewner_ratio(A_nd2, E_nd2, 0.5 * (1.0 + 2.0 ** (-48)))
    assert c_nd2_eq["status"] == "indeterminate_boundary" and abs(c_nd2_eq["primal_lb"] - 0.5) < 1e-14 and c_nd2_eq["rel_gap"] > 0.1
    assert c_nd2_inf["status"] == "infeasible" and math.isnan(c_nd2_inf["ratio"])
    # Rotated (non-diagonal) version of E_nd2 must NEVER report a fake gap=0 certificate or finite infeasible value
    th_r = 0.73
    U_r3 = np.array(
        [[math.cos(th_r), -math.sin(th_r), 0.0], [math.sin(th_r), math.cos(th_r), 0.0], [0.0, 0.0, 1.0]],
        dtype=np.complex128,
    )
    c_nd2_rot_eq = certify_floor_regularized_loewner_ratio(U_r3 @ A_nd2 @ U_r3.conj().T, U_r3 @ E_nd2 @ U_r3.conj().T, 0.5)
    c_nd2_rot_inf = certify_floor_regularized_loewner_ratio(
        U_r3 @ A_nd2 @ U_r3.conj().T, U_r3 @ E_nd2 @ U_r3.conj().T, 0.5 * (1.0 + 2.0 ** (-48))
    )
    assert c_nd2_rot_eq["status"] == "indeterminate_boundary" and (math.isnan(c_nd2_rot_eq["rel_gap"]) or c_nd2_rot_eq["rel_gap"] > 0.1)
    assert c_nd2_rot_inf["status"] in ("infeasible", "indeterminate_boundary") and math.isnan(c_nd2_rot_inf["primal_lb"])
    # Rotated non-diagonal near-boundary interior with gap 2^-32 and p_min = 1 - 2^-48 (true opt ~ 2^-16 = 1.52588e-5)
    th_m1 = 0.731
    U_r2 = np.array(
        [[math.cos(th_m1), -math.sin(th_m1)], [math.sin(th_m1), math.cos(th_m1)]],
        dtype=np.complex128,
    )
    E_rot_nb = herm(U_r2 @ np.diag([1.0, 1.0 - 2.0 ** (-32)]).astype(np.complex128) @ U_r2.conj().T)
    A_rot_nb = herm(U_r2 @ np.diag([0.0, 1.0]).astype(np.complex128) @ U_r2.conj().T)
    p_rot_nb = 1.0 - 2.0 ** (-48)
    c_rot_nb = certify_floor_regularized_loewner_ratio(A_rot_nb, E_rot_nb, p_rot_nb)
    assert c_rot_nb["status"] == "indeterminate_boundary"
    assert 0.0 <= c_rot_nb["primal_lb"] <= 1.526e-5 <= c_rot_nb["dual_ub"]
    assert math.isnan(floor_regularized_loewner_ratio(A_rot_nb, E_rot_nb, p_rot_nb))
    # Small-p_min constrained input E=diag(1, 1e-11), p_min = 1e-11 + 5e-15 (must NOT bypass into unconstrained!)
    E_sm_p = np.diag([1.0, 1e-11]).astype(np.complex128)
    A_sm_p = np.diag([0.0, 1.0]).astype(np.complex128)
    p_sm_p = 1e-11 + 5e-15
    c_small_p = certify_floor_regularized_loewner_ratio(A_sm_p, E_sm_p, p_sm_p)
    opt_sm_p = (1.0 - (p_sm_p - 1e-11) / (1.0 - 1e-11)) / p_sm_p
    assert c_small_p["status"] == "primal_dual_certified"
    assert c_small_p["primal_witness_E"] >= p_sm_p
    assert abs(c_small_p["ratio"] - opt_sm_p) / opt_sm_p < 1e-10
    assert c_small_p["rel_gap"] < 1e-10
    # Non-commuting 4x4 interior Hermitian PSD regression (Hellmann-Feynman primal-dual tightness)
    rng_nc = np.random.default_rng(20261201)
    G_nc_e = rng_nc.normal(size=(4, 4)) + 1j * rng_nc.normal(size=(4, 4))
    G_nc_a = rng_nc.normal(size=(4, 4)) + 1j * rng_nc.normal(size=(4, 4))
    E_nc4 = herm(G_nc_e @ G_nc_e.conj().T)
    A_nc4 = herm(G_nc_a @ G_nc_a.conj().T)
    w_nc4 = linalg.eigvalsh(E_nc4)
    p_nc4 = float(0.45 * w_nc4[0] + 0.55 * w_nc4[-1])
    c_nc4 = certify_floor_regularized_loewner_ratio(A_nc4, E_nc4, p_nc4)
    assert c_nc4["status"] == "primal_dual_certified"
    assert c_nc4["primal_witness_E"] >= p_nc4
    assert c_nc4["rel_gap"] < 1e-10
    # R7 external-referee soundness regressions (A, B, C, extreme-scale 2^-540/2^-600, ill-cond 0.5, label-swap NaN):
    # (A1) Ill-conditioned unconstrained det=1 exact binary64 matrix: true f = 15/16 = 0.9375
    E_ic1 = (2.0 ** (-22)) * np.array([[422501.0, 423151.0], [423151.0, 423802.0]], dtype=np.complex128)
    c_ic1 = certify_floor_regularized_loewner_ratio((15.0 / 16.0) * E_ic1, E_ic1, 1e-13)
    assert c_ic1["status"] == "indeterminate_ill_conditioned"
    assert c_ic1["primal_lb"] <= 0.9375 <= c_ic1["dual_ub"]
    assert math.isnan(floor_regularized_loewner_ratio((15.0 / 16.0) * E_ic1, E_ic1, 1e-13))
    # (A2) Ill-conditioned unconstrained rank-1 + 2^-40 I: true f = 0.5
    v_ic2 = np.array([2.0, 3.0], dtype=np.complex128)
    E_ic2 = np.outer(v_ic2, v_ic2.conj()) / 16.0 + (2.0 ** (-40)) * np.eye(2, dtype=np.complex128)
    c_ic2 = certify_floor_regularized_loewner_ratio(0.5 * E_ic2, E_ic2, 2.0 ** (-42))
    assert c_ic2["status"] == "indeterminate_ill_conditioned"
    assert c_ic2["primal_lb"] <= 0.5 <= c_ic2["dual_ub"]
    assert math.isnan(floor_regularized_loewner_ratio(0.5 * E_ic2, E_ic2, 2.0 ** (-42)))
    # (B) Unresolved boundary with float64 dot-product rounding: true f_1 = 0 (primal_lb MUST NOT exceed 0!)
    v_b0 = np.array([3.0, 2.0, 5.0], dtype=np.complex128)
    D_b0 = np.outer(v_b0, v_b0.conj())
    E_b0 = np.zeros((4, 4), dtype=np.complex128)
    E_b0[:3, :3] = np.eye(3, dtype=np.complex128) - (2.0 ** (-52)) * D_b0
    A_b0 = np.zeros((4, 4), dtype=np.complex128)
    A_b0[:3, :3] = D_b0 / 64.0
    c_b0 = certify_floor_regularized_loewner_ratio(A_b0, E_b0, 1.0)
    assert c_b0["status"] == "indeterminate_boundary"
    assert c_b0["primal_lb"] == 0.0 and c_b0["dual_ub"] >= 0.59375
    assert math.isnan(floor_regularized_loewner_ratio(A_b0, E_b0, 1.0))
    # (C) Tiny-defect scale-invariant bisection & dimensionless rel_gap (s=2^-140, p=2^-70 & s=2^-128, p=2^-64)
    E_td = np.diag([1.0, 0.0]).astype(np.complex128)
    s_140, s_128 = 2.0 ** (-140), 2.0 ** (-128)
    c_td140 = certify_floor_regularized_loewner_ratio(s_140 * E_td, E_td, 2.0 ** (-70))
    c_td128 = certify_floor_regularized_loewner_ratio(s_128 * E_td, E_td, 2.0 ** (-64))
    assert c_td140["status"] == "primal_dual_certified" and c_td140["rel_gap"] < 1e-12
    assert abs(c_td140["ratio"] - s_140) <= 1e-12 * s_140
    assert c_td128["status"] == "primal_dual_certified" and c_td128["rel_gap"] < 1e-12
    assert abs(c_td128["ratio"] - s_128) <= 1e-12 * s_128
    # (D) Extreme-scale underflow-free diagonal check & power-of-2 pre-scaled eigh (h=2^-540 and 2^-600; true f=1)
    M_sc = np.zeros((3, 3), dtype=np.complex128)
    M_sc[:2, :2] = np.array([[0.5, 0.25], [0.25, 0.5]], dtype=np.complex128)
    c_sc540 = certify_floor_regularized_loewner_ratio((2.0 ** (-540)) * M_sc, (2.0 ** (-540)) * M_sc, (5.0 / 8.0) * (2.0 ** (-540)))
    c_sc600 = certify_floor_regularized_loewner_ratio((2.0 ** (-600)) * M_sc, (2.0 ** (-600)) * M_sc, (5.0 / 8.0) * (2.0 ** (-600)))
    assert c_sc540["status"] == "primal_dual_certified" and abs(c_sc540["ratio"] - 1.0) < 1e-12 and c_sc540["rel_gap"] < 1e-12
    assert c_sc600["status"] == "primal_dual_certified" and abs(c_sc600["ratio"] - 1.0) < 1e-12 and c_sc600["rel_gap"] < 1e-12
    # (E) Label-order-invariant NaN-propagating aggregation on audit_instrument_bidir (Ref 2 §4.1)
    s_sw = 2.0 ** (-48)
    phi_sw = np.array([math.sqrt(s_sw), math.sqrt(1.0 - s_sw)], dtype=np.complex128)
    K0_sw = np.outer(phi_sw, np.array([0.0, 1.0], dtype=np.complex128))
    K1_sw = np.diag([1.0, 0.0]).astype(np.complex128)
    bi_sw_01 = audit_instrument_bidir([[K0_sw], [K1_sw]], 2)
    bi_sw_10 = audit_instrument_bidir([[K1_sw], [K0_sw]], 2)
    assert math.isnan(bi_sw_01["delta_B"]) and math.isnan(bi_sw_10["delta_B"])
    assert bi_sw_01["has_indeterminate"] and bi_sw_10["has_indeterminate"]
    # (F) R8 external-referee interior one-sided rounding & subnormal scaling regressions:
    # (F1) Ill-conditioned det=1 matrix on interior floors p = 15*2^-42 (15/16) and p = 1.5e-12 (55/64)
    c_ic1_int = certify_floor_regularized_loewner_ratio((15.0 / 16.0) * E_ic1, E_ic1, 15.0 * (2.0 ** (-42)))
    c_ic1_int2 = certify_floor_regularized_loewner_ratio((55.0 / 64.0) * E_ic1, E_ic1, 1.5e-12)
    assert c_ic1_int["status"] == "indeterminate_interior_gap" and c_ic1_int["primal_lb"] <= 0.9375 <= c_ic1_int["dual_ub"]
    assert math.isnan(floor_regularized_loewner_ratio((15.0 / 16.0) * E_ic1, E_ic1, 15.0 * (2.0 ** (-42))))
    assert c_ic1_int2["status"] == "indeterminate_interior_gap" and c_ic1_int2["primal_lb"] <= (55.0 / 64.0) <= c_ic1_int2["dual_ub"]
    assert math.isnan(floor_regularized_loewner_ratio((55.0 / 64.0) * E_ic1, E_ic1, 1.5e-12))
    # (F2) Near-edge interior (lambda_max(E) - p = 25*2^-44 ~ 1.42e-12) on BOTH float64 and complex128 (truths 5/24 & 25/64)
    g_ne = np.array([3.0, 4.0], dtype=np.float64)
    v_ne = np.array([-4.0, 3.0], dtype=np.float64)
    E_ne1_f = (5.0 / 8.0) * np.eye(2, dtype=np.float64) + (2.0 ** (-44)) * (np.outer(g_ne, g_ne) - 2.0 * np.outer(v_ne, v_ne))
    A_ne1_f = np.outer(v_ne, v_ne) / 64.0
    c_ne1_f = certify_floor_regularized_loewner_ratio(A_ne1_f, E_ne1_f, 5.0 / 8.0)
    c_ne1_c = certify_floor_regularized_loewner_ratio(A_ne1_f.astype(np.complex128), E_ne1_f.astype(np.complex128), 5.0 / 8.0)
    for c_ne in (c_ne1_f, c_ne1_c):
        assert c_ne["status"] == "primal_dual_certified"
        assert c_ne["primal_lb"] <= (5.0 / 24.0) <= c_ne["dual_ub"]
        assert c_ne["rel_gap"] < 1e-11
    E_ne2_f = (3.0 / 8.0) * np.eye(2, dtype=np.float64) + (2.0 ** (-44)) * np.array([[11.0, 48.0], [48.0, 39.0]], dtype=np.float64)
    A_ne2_f = np.array([[16.0, -12.0], [-12.0, 9.0]], dtype=np.float64) / 128.0
    c_ne2_f = certify_floor_regularized_loewner_ratio(A_ne2_f, E_ne2_f, 3.0 / 8.0)
    c_ne2_c = certify_floor_regularized_loewner_ratio(A_ne2_f.astype(np.complex128), E_ne2_f.astype(np.complex128), 3.0 / 8.0)
    for c_ne in (c_ne2_f, c_ne2_c):
        assert c_ne["status"] == "primal_dual_certified"
        assert c_ne["primal_lb"] <= (25.0 / 64.0) <= c_ne["dual_ub"]
        assert c_ne["rel_gap"] < 1e-11
    # (F3) Subnormal exponent scaling (A = 2^-1025 E and 2^-1074 E, plus non-diagonal 2^-1025 E; zero OverflowError)
    s_1025 = math.ldexp(1.0, -1025)
    s_1074 = math.ldexp(1.0, -1074)
    c_sub1025 = certify_floor_regularized_loewner_ratio(s_1025 * E_td, E_td, 0.5)
    c_sub1074 = certify_floor_regularized_loewner_ratio(s_1074 * E_td, E_td, 0.5)
    c_sub1025_nd = certify_floor_regularized_loewner_ratio(s_1025 * M_sc[:2, :2], M_sc[:2, :2], 0.625)
    assert c_sub1025["status"] == "primal_dual_certified" and c_sub1025["ratio"] == s_1025 and c_sub1025["rel_gap"] == 0.0
    assert c_sub1074["status"] == "primal_dual_certified" and c_sub1074["ratio"] == s_1074 and c_sub1074["rel_gap"] == 0.0
    assert c_sub1025_nd["status"] == "primal_dual_certified" and c_sub1025_nd["primal_lb"] <= s_1025 <= c_sub1025_nd["dual_ub"]
    # (G) R9 external-referee exact-rational diagonal & edge-guard regressions (Ref 1 §2 / App A & Ref 2 §2):
    # (G1) Multi-scale diagonal edge product underflow p = 2^-k (k=536, 537, 1000; exact truth 2/3)
    c_diag_23 = {}
    for k_d in (536, 537, 1000):
        p_d = math.ldexp(1.0, -k_d)
        c_dk = certify_floor_regularized_loewner_ratio(
            np.diag([0.0, p_d, 0.5 * p_d, 0.0]), np.diag([1.0, 2.0 * p_d, 0.5 * p_d, 0.0]), p_d
        )
        assert c_dk["status"] == "primal_dual_certified"
        assert Fraction(c_dk["primal_lb"]) <= Fraction(2, 3) <= Fraction(c_dk["dual_ub"])
        c_diag_23[k_d] = c_dk
    # (G2) Multi-scale diagonal edge product underflow p = 2^-536 (exact truth 5/6)
    p_536 = math.ldexp(1.0, -536)
    c_diag_56 = certify_floor_regularized_loewner_ratio(
        np.diag([0.5, 1.5 * p_536, 0.5 * p_536]), np.diag([1.0, 2.0 * p_536, 0.5 * p_536]), p_536
    )
    assert c_diag_56["status"] == "primal_dual_certified"
    assert Fraction(c_diag_56["primal_lb"]) <= Fraction(5, 6) <= Fraction(c_diag_56["dual_ub"])
    # (G3) Tiny floor p = 2^-1074 with E=I, A=I/2 (must NOT raise ZeroDivisionError; exact 1/2)
    c_tiny_p_unc = certify_floor_regularized_loewner_ratio(0.5 * np.eye(2), np.eye(2), s_1074)
    assert c_tiny_p_unc["status"] == "unconstrained" and c_tiny_p_unc["ratio"] == 0.5 and c_tiny_p_unc["rel_gap"] == 0.0
    # (G4) Non-representable subnormal exact optimum 4w/3 in (w, 2w) -> [w, 2w], indeterminate_interior_gap, scalar NaN
    c_sub_43 = certify_floor_regularized_loewner_ratio(np.diag([s_1074, 0.0]), np.diag([0.75, 0.0]), 0.5)
    assert c_sub_43["status"] == "indeterminate_interior_gap"
    assert c_sub_43["primal_lb"] == s_1074 and c_sub_43["dual_ub"] == 2.0 * s_1074
    assert math.isnan(floor_regularized_loewner_ratio(np.diag([s_1074, 0.0]), np.diag([0.75, 0.0]), 0.5))
    # (G5) Strictly infeasible non-diagonal E = I/2 - F with A = 0, p = 1/2 (must NOT return zero_A)
    k_14 = float(2 ** 14)
    F_z0 = math.ldexp(1.0, -30) * np.array([[k_14 * k_14 + 1.0, k_14], [k_14, 1.0]], dtype=np.float64)
    c_z0_inf = certify_floor_regularized_loewner_ratio(np.zeros((2, 2)), 0.5 * np.eye(2) - F_z0, 0.5)
    assert c_z0_inf["status"] in ("infeasible", "indeterminate_boundary")
    assert math.isnan(floor_regularized_loewner_ratio(np.zeros((2, 2)), 0.5 * np.eye(2) - F_z0, 0.5))
    # (J) R10 directed outward scaling, post-scaling gap gating, non-diagonal A boundary, and numerical-audit regressions:
    #     Ref 1 App A + Ref 2 §2: boundary 1/3, rotated 4w/3, interior 8w/3, basis-invariant 16w/3, multi-D boundary,
    #     scale-1 Pauli 4/3 (inv_pt_safe), near-boundary diagonal enclosure, p_min=0/underflow no-crash, NaN rejection, M=1 bidir.
    w_r10 = math.ldexp(1.0, -1074)
    u_r10 = Fraction(w_r10)
    c_r10_bnd = certify_floor_regularized_loewner_ratio(
        np.array([[0.25, 1.0 / 64.0], [1.0 / 64.0, 3.0 / 16.0]], dtype=np.complex128),
        np.diag([0.75, 0.5]).astype(np.complex128),
        0.75,
    )
    assert c_r10_bnd["status"] == "boundary_max_eigenspace"
    assert Fraction(c_r10_bnd["primal_lb"]) <= Fraction(1, 3) <= Fraction(c_r10_bnd["dual_ub"])
    c_r10_rot43 = certify_floor_regularized_loewner_ratio(
        w_r10 * np.eye(2, dtype=np.complex128),
        np.array([[0.875, 0.125], [0.125, 0.875]], dtype=np.complex128),
        0.5,
    )
    assert c_r10_rot43["status"] == "indeterminate_ill_conditioned"
    assert Fraction(c_r10_rot43["primal_lb"]) <= 4 * u_r10 / 3 <= Fraction(c_r10_rot43["dual_ub"])
    assert math.isnan(floor_regularized_loewner_ratio(w_r10 * np.eye(2), np.array([[0.875, 0.125], [0.125, 0.875]]), 0.5))
    A_r10_int83 = np.zeros((4, 4), dtype=np.complex128)
    A_r10_int83[:2, :2] = w_r10
    c_r10_int83 = certify_floor_regularized_loewner_ratio(A_r10_int83, np.diag([0.75, 0.75, 1.0, 0.0]).astype(np.complex128), 0.5)
    assert c_r10_int83["status"] == "indeterminate_interior_gap"
    assert c_r10_int83["primal_lb"] == 2.0 * w_r10 and c_r10_int83["dual_ub"] == 3.0 * w_r10
    assert math.isnan(floor_regularized_loewner_ratio(A_r10_int83, np.diag([0.75, 0.75, 1.0, 0.0]), 0.5))
    P_r10_h = np.ones((2, 2), dtype=np.complex128) * 0.5
    c_r10_16_d = certify_floor_regularized_loewner_ratio((4.0 * w_r10) * np.diag([1.0, 0.0]), 0.75 * np.diag([1.0, 0.0]), 0.5)
    c_r10_16_h = certify_floor_regularized_loewner_ratio((4.0 * w_r10) * P_r10_h, 0.75 * P_r10_h, 0.5)
    assert c_r10_16_d["status"] == "indeterminate_interior_gap" and c_r10_16_h["status"] == "indeterminate_interior_gap"
    assert c_r10_16_d["primal_lb"] == 5.0 * w_r10 and c_r10_16_d["dual_ub"] == 6.0 * w_r10
    assert c_r10_16_h["primal_lb"] == 5.0 * w_r10 and c_r10_16_h["dual_ub"] == 6.0 * w_r10
    # Scale-1 Pauli 4/3 (inv_pt_safe enclosure on primal_dual_certified), NaN guard, p_min_p=0 underflow no-crash, M=1 bidir
    c_r10_pauli = certify_floor_regularized_loewner_ratio(
        np.array([[0.75, 0.25j], [-0.25j, 0.75]], dtype=np.complex128),
        np.array([[0.75, 0.25], [0.25, 0.75]], dtype=np.complex128),
        0.75,
    )
    assert c_r10_pauli["status"] == "primal_dual_certified"
    assert Fraction(c_r10_pauli["primal_lb"]) <= Fraction(4, 3) <= Fraction(c_r10_pauli["dual_ub"])
    c_r10_nan = certify_floor_regularized_loewner_ratio(np.diag([float("nan"), 1.0]), np.eye(2), 0.5)
    assert c_r10_nan["status"] == "indeterminate_nonfinite" and math.isnan(floor_regularized_loewner_ratio(np.diag([float("nan"), 1.0]), np.eye(2), 0.5, allow_indeterminate=True))
    c_r10_p0u = certify_floor_regularized_loewner_ratio(
        w_r10 * np.ones((2, 2), dtype=np.complex128),
        np.diag([math.ldexp(1.0, 100), 0.0]).astype(np.complex128),
        w_r10,
    )
    assert c_r10_p0u["status"] == "indeterminate_interior_gap" and c_r10_p0u["primal_lb"] <= 1.0 <= c_r10_p0u["dual_ub"]
    bi_m1 = audit_instrument_bidir([[np.eye(2, dtype=np.complex128)]], d=2)
    assert bi_m1["delta_F"] == 0.0 and bi_m1["delta_B"] == 0.0
    floor_reg_regression = {
        "scale_1e13_ratio": c_fl_a["ratio"],
        "scale_1e13_rel_gap": c_fl_a["rel_gap"],
        "boundary_0p8_ratio": c_fl_b1["ratio"],
        "boundary_0p5_ratio": c_fl_b2["ratio"],
        "infeasible_is_nan": bool(math.isnan(c_fl_c["ratio"])),
        "near_deg_p1_status": c_nd1_eq["status"],
        "near_deg_p1_primal_lb": c_nd1_eq["primal_lb"],
        "near_deg_p1_dual_ub": c_nd1_eq["dual_ub"],
        "near_deg_interior_status": c_nd1_in["status"],
        "near_deg_interior_primal_lb": c_nd1_in["primal_lb"],
        "near_deg_infeasible_2m49_status": c_nd1_inf["status"],
        "near_deg_half_status": c_nd2_eq["status"],
        "near_deg_half_primal_lb": c_nd2_eq["primal_lb"],
        "near_deg_half_infeasible_2m48_status": c_nd2_inf["status"],
        "near_deg_rotated_eq_status": c_nd2_rot_eq["status"],
        "near_deg_rotated_inf_status": c_nd2_rot_inf["status"],
        "rotated_gap_2m32_p_2m48_status": c_rot_nb["status"],
        "rotated_gap_2m32_p_2m48_primal_lb": c_rot_nb["primal_lb"],
        "rotated_gap_2m32_p_2m48_dual_ub": c_rot_nb["dual_ub"],
        "small_pmin_1e11_plus_5e15_status": c_small_p["status"],
        "small_pmin_1e11_plus_5e15_ratio": c_small_p["ratio"],
        "small_pmin_1e11_plus_5e15_rel_gap": c_small_p["rel_gap"],
        "noncommuting_4x4_interior_status": c_nc4["status"],
        "noncommuting_4x4_interior_ratio": c_nc4["ratio"],
        "noncommuting_4x4_interior_rel_gap": c_nc4["rel_gap"],
        "ill_cond_det1_15_16_status": c_ic1["status"],
        "ill_cond_det1_15_16_primal_lb": c_ic1["primal_lb"],
        "ill_cond_det1_15_16_dual_ub": c_ic1["dual_ub"],
        "ill_cond_det1_int_15_16_status": c_ic1_int["status"],
        "ill_cond_det1_int_15_16_primal_lb": c_ic1_int["primal_lb"],
        "ill_cond_det1_int_15_16_dual_ub": c_ic1_int["dual_ub"],
        "ill_cond_det1_int_55_64_status": c_ic1_int2["status"],
        "ill_cond_det1_int_55_64_primal_lb": c_ic1_int2["primal_lb"],
        "ill_cond_det1_int_55_64_dual_ub": c_ic1_int2["dual_ub"],
        "ill_cond_rank1_0p5_status": c_ic2["status"],
        "ill_cond_rank1_0p5_primal_lb": c_ic2["primal_lb"],
        "ill_cond_rank1_0p5_dual_ub": c_ic2["dual_ub"],
        "near_edge_5_24_f64_status": c_ne1_f["status"],
        "near_edge_5_24_f64_rel_gap": c_ne1_f["rel_gap"],
        "near_edge_25_64_c128_status": c_ne2_c["status"],
        "near_edge_25_64_c128_rel_gap": c_ne2_c["rel_gap"],
        "boundary_rounding_zero_status": c_b0["status"],
        "boundary_rounding_zero_primal_lb": c_b0["primal_lb"],
        "boundary_rounding_zero_dual_ub": c_b0["dual_ub"],
        "tiny_defect_2m140_status": c_td140["status"],
        "tiny_defect_2m140_rel_gap": c_td140["rel_gap"],
        "tiny_defect_2m128_status": c_td128["status"],
        "tiny_defect_2m128_rel_gap": c_td128["rel_gap"],
        "subnormal_2m1025_status": c_sub1025["status"],
        "subnormal_2m1025_rel_gap": c_sub1025["rel_gap"],
        "subnormal_2m1074_exact": bool(c_sub1074["ratio"] == s_1074),
        "subnormal_2m1025_nondiag_rel_gap": c_sub1025_nd["rel_gap"],
        "diag_edge_2m536_2_3_rel_gap": c_diag_23[536]["rel_gap"],
        "diag_edge_2m537_2_3_rel_gap": c_diag_23[537]["rel_gap"],
        "diag_edge_2m536_5_6_rel_gap": c_diag_56["rel_gap"],
        "tiny_floor_2m1074_unc_status": c_tiny_p_unc["status"],
        "subnormal_4w_3_status": c_sub_43["status"],
        "nondiag_zeroA_infeasible_status": c_z0_inf["status"],
        "scale_underflow_2m540_status": c_sc540["status"],
        "scale_underflow_2m540_ratio": c_sc540["ratio"],
        "scale_underflow_2m600_status": c_sc600["status"],
        "scale_underflow_2m600_ratio": c_sc600["ratio"],
        "bidir_label_swap_both_nan": bool(math.isnan(bi_sw_01["delta_B"]) and math.isnan(bi_sw_10["delta_B"])),
        "r10_nondiag_boundary_1_3_encloses": bool(Fraction(c_r10_bnd["primal_lb"]) <= Fraction(1, 3) <= Fraction(c_r10_bnd["dual_ub"])),
        "r10_rotated_4w_3_status": c_r10_rot43["status"],
        "r10_interior_8w_3_status": c_r10_int83["status"],
        "r10_hadamard_16w_3_status": c_r10_16_h["status"],
        "r10_pauli_4_3_rel_gap": c_r10_pauli["rel_gap"],
        "r10_nan_rejected_status": c_r10_nan["status"],
    }

    # Explicit continuous non-PVM d = M + 1 families for M = 2, 3, 4 (certified on exact analytic supports!)
    d_eq_M_plus_1_families = {}
    for M_loc in (2, 3, 4):
        rows_fam = []
        d_loc = M_loc + 1
        I_loc = np.eye(d_loc, dtype=np.complex128)
        for th in (0.01, 0.05, 0.1, 0.2, 0.4):
            br = build_d_eq_M_plus_1_family(M_loc, th)
            Es_f = [branch_effect(ks) for ks in br]
            target = ((M_loc - 1.0) / M_loc) * (math.sin(th) ** 2)
            dF_ex, dB_ex = 0.0, 0.0
            for x in range(M_loc):
                mask = np.zeros(d_loc, dtype=bool)
                mask[x] = True
                mask[M_loc] = True
                cF = certify_loewner_ratio(cp_dual(br[x], I_loc - Es_f[x]), Es_f[x], exact_support_mask=mask)
                cB = certify_loewner_ratio(
                    sum(cp_dual(br[y], Es_f[x]) for y in range(M_loc) if y != x),
                    Es_f[x],
                    exact_support_mask=mask,
                )
                assert cF["status"] == "exact_support_finite" and cB["status"] == "exact_support_finite"
                dF_ex = max(dF_ex, cF["ratio"])
                dB_ex = max(dB_ex, cB["ratio"])
            assert abs(dF_ex - target) < 1e-12
            assert abs(dB_ex - target) < 1e-12
            rows_fam.append({"theta": th, "delta_F": dF_ex, "delta_B": dB_ex})
        d_eq_M_plus_1_families[f"d{M_loc+1}_M{M_loc}"] = rows_fam

    res["universal_d_eq_M_collapse"] = {
        "d_eq_M_audit": collapse_audit,
        "exact_d_eq_M_saturation_family": exact_d_eq_M_sat,
        "pvm_discontinuity_vs_floor_continuity": pvm_discont_rows,
        "floor_regularized_regression_suite": floor_reg_regression,
        "scatter_points": scatter_points,
        "d_eq_M_plus_1_continuous_families": d_eq_M_plus_1_families,
    }
    return res


# =============================================================================
# MODULE S5: Exact 10x10 U_dep, 4x4 U_backflow & Symmetric Markov Reset Recovery
# =============================================================================

def build_U_dep() -> np.ndarray:
    """
    Exact 10x10 real orthogonal Stinespring unitary U_dep on C^2_S x C^5_E (matching
    ProcessTensorComb.lean and Appendix A of the manuscript). Indexing idx(s, e) = 5*s + e:
      |0,0> -> (|0,1> + |1,2>)/sqrt(2),   |1,0> -> (|0,3> + |1,4>)/sqrt(2),
      |0,1> -> |0,0>,                     |1,1> -> |0,4>,
      |0,2> -> (|0,1> - |1,2>)/sqrt(2),   |1,2> -> |1,0>,
      |0,3> -> |0,2>,                     |1,3> -> |1,3>,
      |0,4> -> (|0,3> - |1,4>)/sqrt(2),   |1,4> -> |1,1>.
    Step 1 from |psi, 0> produces the completely depolarizing marginal (1/2) I_2
    (fresh delta_F = delta_B = 1/2), while every post-step-1 state (|0,1>, |0,3> in P_0;
    |1,2>, |1,4> in P_1) preserves its system outcome S on step 2 (comb delta_F = delta_B = 0).
    """
    inv_s2 = 1.0 / math.sqrt(2.0)
    U = np.zeros((10, 10), dtype=np.complex128)
    # Indexing: idx(s, e) = s * 5 + e
    # Col |0,0> = 0: (|0,1> + |1,2>)/sqrt(2)
    U[1, 0] = inv_s2; U[7, 0] = inv_s2
    # Col |0,1> = 1: |0,0>
    U[0, 1] = 1.0
    # Col |0,2> = 2: (|0,1> - |1,2>)/sqrt(2)
    U[1, 2] = inv_s2; U[7, 2] = -inv_s2
    # Col |0,3> = 3: |0,2>
    U[2, 3] = 1.0
    # Col |0,4> = 4: (|0,3> - |1,4>)/sqrt(2)
    U[3, 4] = inv_s2; U[9, 4] = -inv_s2
    # Col |1,0> = 5: (|0,3> + |1,4>)/sqrt(2)
    U[3, 5] = inv_s2; U[9, 5] = inv_s2
    # Col |1,1> = 6: |0,4>
    U[4, 6] = 1.0
    # Col |1,2> = 7: |1,0>
    U[5, 7] = 1.0
    # Col |1,3> = 8: |1,3>
    U[8, 8] = 1.0
    # Col |1,4> = 9: |1,1>
    U[6, 9] = 1.0
    assert np.linalg.norm(U.conj().T @ U - np.eye(10)) < 1e-14
    assert np.linalg.norm(U @ U.conj().T - np.eye(10)) < 1e-14
    return U


def build_U_backflow() -> np.ndarray:
    """
    Exact 4x4 permutation unitary U_backflow on C^2_S x C^2_E (matching ProcessTensorComb.lean):
      |0,0> -> |0,1>,  |1,0> -> |1,1>,  |0,1> -> |1,0>,  |1,1> -> |0,0>.
    Step 1 from |s, 0> -> |s, 1> realizes an exact PVM (fresh delta_F = fresh delta_B = 0),
    whereas step 2 from |s, 1> -> |1-s, 0> deterministically flips the outcome
    (comb delta_F = 1, comb delta_B = +inf, comb eta_B = 1).
    """
    U = np.zeros((4, 4), dtype=np.complex128)
    # idx(s, e) = 2*s + e
    U[1, 0] = 1.0  # |0,0> -> |0,1>
    U[3, 2] = 1.0  # |1,0> -> |1,1>
    U[2, 1] = 1.0  # |0,1> -> |1,0>
    U[0, 3] = 1.0  # |1,1> -> |0,0>
    assert np.linalg.norm(U.conj().T @ U - np.eye(4)) < 1e-14
    return U


def audit_s5_process_tensor_comb() -> dict[str, Any]:
    print("[S5] 10x10 U_dep, 4x4 U_backflow & symmetric forward/backward Markov reset recovery...")
    res: dict[str, Any] = {}
    P0 = np.diag([1.0, 0.0]).astype(np.complex128)
    P1 = np.diag([0.0, 1.0]).astype(np.complex128)

    # 1. U_dep audit
    U_dep = build_U_dep()
    rho_E5 = np.zeros((5, 5), dtype=np.complex128); rho_E5[0, 0] = 1.0
    dep_res = eval_comb_full(U_dep, rho_E5, dS=2, dE=5, proj_S=[P0, P1])
    assert abs(dep_res["fresh_delta_F"] - 0.5) < 1e-12
    assert abs(dep_res["fresh_delta_B"] - 0.5) < 1e-12
    assert dep_res["comb_delta_F"] < 1e-13
    assert dep_res["comb_delta_B"] < 1e-13
    # Verify first-step marginal channel is identically completely depolarizing (1/2) Tr(rho) I_2
    rng = np.random.default_rng(SEED + 500)
    max_dep_err = 0.0
    for _ in range(10):
        A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        rho = herm(A @ A.conj().T); rho /= np.trace(rho).real
        out = U_dep @ np.kron(rho, rho_E5) @ U_dep.conj().T
        red = np.trace(out.reshape(2, 5, 2, 5), axis1=1, axis2=3)
        max_dep_err = max(max_dep_err, float(np.linalg.norm(red - 0.5 * np.eye(2))))
    assert max_dep_err < 1e-13

    # 2. U_backflow audit: exact PVM on step 1 (fresh = 0), deterministic flip on step 2 (comb dF = 1, dB = +inf, eta_B = 1)
    U_bf = build_U_backflow()
    rho_E2 = np.zeros((2, 2), dtype=np.complex128); rho_E2[0, 0] = 1.0
    bf_res = eval_comb_full(U_bf, rho_E2, dS=2, dE=2, proj_S=[P0, P1])
    # Exact analytic support certification on U_dep (E_x = (1/2) I_2) and U_backflow (E_0 = |0><0|, E_1 = |1><1|)
    for x in range(2):
        c_dep_comb = certify_loewner_ratio(
            dep_res["A_ret"][x][1 - x], dep_res["Es"][x], exact_support_mask=np.array([True, True])
        )
        assert c_dep_comb["status"] == "exact_support_finite" and c_dep_comb["ratio"] < 1e-14
        mask_bf = np.array([x == 0, x == 1], dtype=bool)
        c_bf_fr = certify_loewner_ratio(bf_res["A_fr"][x][1 - x], bf_res["Es"][x], exact_support_mask=mask_bf)
        c_bf_dB = certify_loewner_ratio(bf_res["A_ret"][1 - x][x], bf_res["Es"][x], exact_support_mask=mask_bf)
        assert c_bf_fr["status"] == "exact_support_finite" and c_bf_fr["ratio"] < 1e-14
        assert c_bf_dB["status"] == "certified_infinite" and math.isinf(c_bf_dB["ratio"])
    assert bf_res["fresh_delta_F"] < 1e-13
    assert bf_res["fresh_delta_B"] < 1e-13
    assert abs(bf_res["comb_delta_F"] - 1.0) < 1e-12
    assert math.isinf(bf_res["comb_delta_B"])
    assert abs(bf_res["comb_eta_B_worst"] - 1.0) < 1e-12

    # 3. Symmetric Forward & Backward Markov-Reset Interpolation over p_reset in [0, 1]
    p_grid = np.linspace(0.0, 1.0, 21)
    interp_dep = []
    Es_dep = dep_res["Es"]
    Afr_dep = dep_res["A_fr"]
    Aret_dep = dep_res["A_ret"]
    for p in p_grid:
        Ap = [[(1.0 - p) * Aret_dep[x][y] + p * Afr_dep[x][y] for y in range(2)] for x in range(2)]
        dF_p = _nan_propagating_max([generalized_max_ratio(Ap[x][1 - x], Es_dep[x]) for x in range(2)])
        dB_p = _nan_propagating_max([generalized_max_ratio(Ap[1 - x][x], Es_dep[x]) for x in range(2)])
        mu_F = _nan_propagating_max([
            _nan_propagating_max([
                generalized_max_ratio(Afr_dep[x][1 - x] - Ap[x][1 - x], Es_dep[x]),
                generalized_max_ratio(Ap[x][1 - x] - Afr_dep[x][1 - x], Es_dep[x]),
            ])
            for x in range(2)
        ])
        mu_B = _nan_propagating_max([
            _nan_propagating_max([
                generalized_max_ratio(Afr_dep[1 - x][x] - Ap[1 - x][x], Es_dep[x]),
                generalized_max_ratio(Ap[1 - x][x] - Afr_dep[1 - x][x], Es_dep[x]),
            ])
            for x in range(2)
        ])
        assert dep_res["fresh_delta_F"] <= dF_p + mu_F + 1e-11
        assert dep_res["fresh_delta_B"] <= dB_p + mu_B + 1e-11
        # Verify memory-conditioned comb full-rank bound (Proposition 1(c) / R1):
        # On U_dep, lambda = 1/2, mu_B(p) = (1-p)/2, so c = 1 - lambda - mu_B = p/2 <= delta_B^(p) = p/2 (exact saturation!),
        # and Ap[1-x][x] = (p/4) I_2, Ap[0][x] + Ap[1][x] = (1/2) I_2, giving exact eta_B^(p) = p/2 >= c/(1+c) = (p/2)/(1+p/2)!
        c_mem = max(0.0, 1.0 - 0.5 - mu_B)
        eta_p = _nan_propagating_max([
            generalized_max_ratio(Ap[1 - x][x], Ap[0][x] + Ap[1][x])
            for x in range(2)
        ])
        assert dB_p >= c_mem - 1e-11
        assert dF_p + dB_p + mu_F + mu_B >= 1.0 - 1e-11
        if c_mem > 1e-12:
            assert eta_p >= c_mem / (1.0 + c_mem) - 1e-11
        interp_dep.append({
            "p_reset": float(p),
            "delta_F_comb_p": float(dF_p),
            "delta_B_comb_p": float(dB_p),
            "mu_rel_F": float(mu_F),
            "mu_rel_B": float(mu_B),
            "memory_floor_c": float(c_mem),
            "eta_B_comb_p": float(eta_p),
            "eta_B_memory_floor": float(c_mem / (1.0 + c_mem)) if c_mem > 0.0 else 0.0,
            "sum_F_bound": float(dF_p + mu_F),
            "sum_B_bound": float(dB_p + mu_B),
        })

    interp_bf = []
    Es_bf = bf_res["Es"]
    Afr_bf = bf_res["A_fr"]
    Aret_bf = bf_res["A_ret"]
    for p in p_grid:
        Ap = [[(1.0 - p) * Aret_bf[x][y] + p * Afr_bf[x][y] for y in range(2)] for x in range(2)]
        dF_p = _nan_propagating_max([
            generalized_max_ratio(Ap[x][1 - x], Es_bf[x], exact_support_mask=np.array([x == 0, x == 1], dtype=bool))
            for x in range(2)
        ])
        mu_F = _nan_propagating_max([
            _nan_propagating_max([
                generalized_max_ratio(
                    Afr_bf[x][1 - x] - Ap[x][1 - x], Es_bf[x], exact_support_mask=np.array([x == 0, x == 1], dtype=bool)
                ),
                generalized_max_ratio(
                    Ap[x][1 - x] - Afr_bf[x][1 - x], Es_bf[x], exact_support_mask=np.array([x == 0, x == 1], dtype=bool)
                ),
            ])
            for x in range(2)
        ])
        assert bf_res["fresh_delta_F"] <= dF_p + mu_F + 1e-11
        interp_bf.append({
            "p_reset": float(p),
            "delta_F_comb_p": float(dF_p),
            "mu_rel_F": float(mu_F),
            "sum_F_bound": float(dF_p + mu_F),
        })

    # Verify exact simultaneous forward & backward saturation on U_dep at p=0: 0 + 0.5 = 0.5!
    assert abs(interp_dep[0]["sum_F_bound"] - 0.5) < 1e-12
    assert abs(interp_dep[0]["sum_B_bound"] - 0.5) < 1e-12

    # 4. Mixed-bath tiny-weight regression (Ref 1 R5 §4.3):
    #    U = I x |0><0| + X x |1><1|, rho_E = diag(1 - w, w) for w in {2^-48, 2^-49, 2^-50, 2^-52}.
    #    Exact truth for every w > 0: fresh_delta_F = w, comb_delta_F = 1.
    #    Never drop w <= 1e-15 before building effects; also surface bath_rank_unresolved & indeterminate Loewner diagnostics.
    X2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    U_mix = np.kron(np.eye(2, dtype=np.complex128), P0) + np.kron(X2, P1)
    mixed_bath_rows = []
    for k_pow in (48, 49, 50, 52):
        w_tiny = 2.0 ** (-k_pow)
        rho_mix = np.diag([1.0 - w_tiny, w_tiny]).astype(np.complex128)
        res_mix = eval_comb_full(U_mix, rho_mix, dS=2, dE=2, proj_S=[P0, P1])
        assert abs(res_mix["fresh_delta_F"] - w_tiny) <= 1e-12 * w_tiny + 1e-26
        assert abs(res_mix["comb_delta_F"] - 1.0) < 1e-12
        assert res_mix["bath_rank_unresolved"] is True
        assert res_mix["has_indeterminate_loewner"] is True
        mixed_bath_rows.append({
            "w_pow2": -k_pow,
            "w": w_tiny,
            "fresh_delta_F": res_mix["fresh_delta_F"],
            "comb_delta_F": res_mix["comb_delta_F"],
            "bath_rank_unresolved": res_mix["bath_rank_unresolved"],
            "has_indeterminate_loewner": res_mix["has_indeterminate_loewner"],
        })

    # 5. Tiny-outcome uniform-prior retrodiction regression (Ref 1 R7 §3):
    #    32D permutation unitary U|s,a,b,j> = |a,b,s,j>, bath weights (1-2w, w, w, 0) with w = 2^-120.
    #    Outcome b=1 has exact unnormalized trace denominator 2w ~ 1.5046e-36 << 1e-30 and exact
    #    conditional error 1.0 (must NOT be corrupted by a fixed 1e-30 denominator floor).
    w_up = 2.0 ** (-120)
    U_up32 = np.zeros((32, 32), dtype=np.complex128)
    for s_b in range(2):
        for a_b in range(2):
            for b_b in range(2):
                for j_b in range(4):
                    U_up32[16 * a_b + 8 * b_b + 4 * s_b + j_b, 16 * s_b + 8 * a_b + 4 * b_b + j_b] = 1.0
    w_up_vec = np.zeros(16, dtype=np.float64)
    w_up_vec[:3] = [1.0 - 2.0 ** (-40), 2.0 ** (-40) - 2.0 ** (-80), 2.0 ** (-80) - 2.0 * w_up]
    w_up_vec[4] = w_up
    w_up_vec[8] = w_up
    act_up = w_up_vec > 0.0
    ens_up = (w_up_vec[act_up], np.eye(16, dtype=np.complex128)[:, act_up])
    res_up32 = eval_comb_full(U_up32, np.diag(w_up_vec).astype(np.complex128), dS=2, dE=16, proj_S=[P0, P1], bath_ensemble=ens_up)
    assert res_up32["comb_eta_B_uniform_prior"] == 1.0
    assert res_up32["comb_eta_B_worst"] == 1.0
    assert not res_up32["bath_rank_unresolved"] and not res_up32["has_indeterminate_loewner"]
    assert not res_up32["uniform_prior_unresolved"]
    # True structural zero-outcome exclusion controls: d = (2, 0) on 32D permutation unitary
    # (a) P(0,0)=3/4, P(1,0)=1/4 -> outcome 1 strictly zero, conditional error on outcome 0 is 1/4;
    # (b) P(0,0)=1 -> outcome 1 strictly zero, conditional error on outcome 0 is 0.
    w_z_quarter = np.zeros(16, dtype=np.float64)
    w_z_quarter[0] = 0.75
    w_z_quarter[8] = 0.25
    act_zq = w_z_quarter > 0.0
    res_up_zq = eval_comb_full(
        U_up32, np.diag(w_z_quarter).astype(np.complex128), dS=2, dE=16, proj_S=[P0, P1],
        bath_ensemble=(w_z_quarter[act_zq], np.eye(16, dtype=np.complex128)[:, act_zq]),
    )
    assert res_up_zq["comb_eta_B_uniform_prior"] == 0.25 and not res_up_zq["uniform_prior_unresolved"]
    w_z_zero = np.zeros(16, dtype=np.float64)
    w_z_zero[0] = 1.0
    res_up_z0 = eval_comb_full(
        U_up32, np.diag(w_z_zero).astype(np.complex128), dS=2, dE=16, proj_S=[P0, P1],
        bath_ensemble=(np.array([1.0]), np.eye(16, dtype=np.complex128)[:, :1]),
    )
    assert res_up_z0["comb_eta_B_uniform_prior"] == 0.0 and not res_up_z0["uniform_prior_unresolved"]
    # 6. Normal-float64 matrix-product cancellation detection (Ref 1 R8 §3 / Appendix B):
    #    Exact d_1 = 3 * 2^-111 cancels to 0.0 in float64; Higham |U||P||U||v| bound MUST flag NaN/unresolved.
    C_cb = np.zeros((64, 64), dtype=np.float64)
    for s_b in range(2):
        for a_b in range(2):
            for b_b in range(2):
                for j_b in range(8):
                    C_cb[32 * a_b + 16 * b_b + 8 * s_b + j_b, 32 * s_b + 16 * a_b + 8 * b_b + j_b] = 1.0
    T_cb = np.eye(32, dtype=np.float64)
    H4_cb = 0.5 * np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]], dtype=np.float64)
    for b_b in (0, 1):
        inds_cb = [16 * a_b + 8 * b_b + j_b for a_b, j_b in ((0, 0), (0, 1), (0, 2), (1, 7))]
        T_cb[np.ix_(inds_cb, inds_cb)] = H4_cb
    U_cb = np.kron(np.eye(2, dtype=np.float64), T_cb) @ C_cb
    v_cb = np.zeros(32, dtype=np.float64)
    v_cb[:8] = [0.5, -(2.0 ** (-54)), 0.5, 0.5, *[x * (2.0 ** (-54)) for x in (2, 52769325, 351164047, 9007199254740985)]]
    V_cb = np.column_stack([v_cb, np.eye(32, dtype=np.float64)[:, 19]])
    w_cb = np.array([0.75, 0.25], dtype=np.float64)
    res_up_cancel = eval_comb_full(U_cb, (V_cb * w_cb) @ V_cb.T, dS=2, dE=32, proj_S=[P0, P1], bath_ensemble=(w_cb, V_cb))
    assert math.isnan(res_up_cancel["comb_eta_B_uniform_prior"]) and res_up_cancel["uniform_prior_unresolved"] is True
    assert math.isnan(res_up_cancel["comb_eta_B_worst"]) and res_up_cancel["has_indeterminate_loewner"] is True
    # 7. Basis-invariant degenerate subnormal 4D bath subspace w = 2^-1074 (Ref 1 & Ref 2 R8/R9 §3/§4):
    #    Both coordinate basis and H4/2-rotated degenerate subspace MUST agree across BOTH retrodiction metrics
    #    AND comb_delta_B/comb_delta_F/comb_joint_eps!
    w_sub = math.ldexp(1.0, -1074)
    U_sub192 = np.zeros((192, 192), dtype=np.float64)
    for s_b in range(2):
        for a_b in range(2):
            for b_b in range(2):
                for j_b in range(24):
                    U_sub192[96 * a_b + 48 * b_b + 24 * s_b + j_b, 96 * s_b + 48 * a_b + 24 * b_b + j_b] = 1.0
    ks_sub = list(range(0, 1061, 53)) + [1072]
    w_sub_all = np.array(
        [math.ldexp(1.0, -ks_sub[i]) - math.ldexp(1.0, -ks_sub[i + 1]) for i in range(21)] + [w_sub] * 4,
        dtype=np.float64,
    )
    V_sub_coord = np.zeros((96, 25), dtype=np.float64)
    for i in range(25):
        V_sub_coord[i, i] = 1.0
    V_sub_rot = V_sub_coord.copy()
    V_sub_rot[np.ix_([21, 22, 23, 24], [21, 22, 23, 24])] = H4_cb
    rho_sub192 = (V_sub_coord * w_sub_all) @ V_sub_coord.T
    res_sub_coord = eval_comb_full(U_sub192, rho_sub192, dS=2, dE=96, proj_S=[P0, P1], bath_ensemble=(w_sub_all, V_sub_coord))
    res_sub_rot = eval_comb_full(U_sub192, rho_sub192, dS=2, dE=96, proj_S=[P0, P1], bath_ensemble=(w_sub_all, V_sub_rot))
    for _rs in (res_sub_coord, res_sub_rot):
        assert _rs["comb_eta_B_uniform_prior"] == 1.0 and _rs["comb_eta_B_worst"] == 1.0
        assert math.isinf(_rs["comb_delta_B"]) and _rs["comb_delta_F"] == w_sub and _rs["comb_joint_eps"] == w_sub
        assert not _rs["uniform_prior_unresolved"] and not _rs["has_indeterminate_loewner"] and not _rs["bath_rank_unresolved"]
    # 8. Sub-binary64 positive-pathway underflow detection (Ref 1 R9 App C, d_1 = 3 * 2^-2151 > 0):
    #    Tropical exponent propagation catches reachable positive paths whose float64 amplitude underflows inside U @ embed.
    J_ac = 96
    C_ac = np.zeros((8 * J_ac, 8 * J_ac), dtype=np.float64)
    for s_b in range(2):
        for a_b in range(2):
            for b_b in range(2):
                for j_b in range(J_ac):
                    C_ac[4 * J_ac * a_b + 2 * J_ac * b_b + J_ac * s_b + j_b, 4 * J_ac * s_b + 2 * J_ac * a_b + J_ac * b_b + j_b] = 1.0
    T_ac = np.eye(4 * J_ac, dtype=np.float64)
    for b_b in (0, 1):
        inds_ac = [2 * J_ac * a_b + J_ac * b_b + j_b for a_b, j_b in ((0, 0), (0, 1), (0, 2), (1, J_ac - 1))]
        T_ac[np.ix_(inds_ac, inds_ac)] = H4_cb
    U_ac = np.kron(np.eye(2, dtype=np.float64), T_ac) @ C_ac
    v_ac = np.zeros(4 * J_ac, dtype=np.float64)
    v_ac[0] = w_sub
    rest_ac = [math.ldexp(n, -e) for e in range(50, 1051, 50) for n in (2, 28504631, 122270539, 1125899906842617)]
    rest_ac += [math.ldexp(n, -1074) for n in (2, 2899, 5015, 16777215)]
    v_ac[3:3 + len(rest_ac)] = rest_ac
    V_ac = np.column_stack([v_ac, np.eye(4 * J_ac, dtype=np.float64)[:, 2 * J_ac + 92]])
    w_ac = np.array([0.75, 0.25], dtype=np.float64)
    res_app_c = eval_comb_full(U_ac, (V_ac * w_ac) @ V_ac.T, dS=2, dE=4 * J_ac, proj_S=[P0, P1], bath_ensemble=(w_ac, V_ac))
    assert math.isnan(res_app_c["comb_eta_B_uniform_prior"]) and res_app_c["uniform_prior_unresolved"] is True
    assert math.isnan(res_app_c["comb_eta_B_worst"]) and res_app_c["has_indeterminate_loewner"] is True
    # 9. Exact dyadic idempotent pure state (1/4) J_4 without bath_ensemble & eval_floor_rigidity_sweep(U_dep) safety:
    psi_j4 = np.full(4, 0.5, dtype=np.complex128)
    P_j4 = np.outer(psi_j4, psi_j4.conj())
    U_j4 = np.kron(np.eye(2, dtype=np.complex128), P_j4) + np.kron(X2, np.eye(4, dtype=np.complex128) - P_j4)
    res_j4 = eval_comb_full(U_j4, P_j4, dS=2, dE=4, proj_S=[P0, P1])
    res_j4_ens = eval_comb_full(U_j4, P_j4, dS=2, dE=4, proj_S=[P0, P1], bath_ensemble=(np.array([1.0]), psi_j4[:, None]))
    assert res_j4["comb_delta_F"] == 0.0 and res_j4["comb_eta_B_uniform_prior"] == 0.0 and not res_j4["bath_rank_unresolved"]
    assert res_j4["comb_delta_F"] == res_j4_ens["comb_delta_F"] and res_j4["comb_eta_B_uniform_prior"] == res_j4_ens["comb_eta_B_uniform_prior"]
    sw_udep = eval_floor_rigidity_sweep(U_dep, rho_E5, dS=2, dE=5, proj_S=[P0, P1])
    assert len(sw_udep) == 1 and math.isnan(sw_udep[0]["actual_trace_dist"])
    # 10. Near-pure rank-2 non-diagonal bath (Ref 1 R10 §3 / App A):
    #     h = [[39/64, c], [c, 25/64]] with c = 0x1.f3998f1b1886cp-2 has exact det = 389898936733991 / 2^104 > 0
    #     (strictly rank 2), even though float64 H@H == H and outer(v,v*) == H both hold.
    #     Exact binary-rational verification MUST reject purity and keep bath_rank_unresolved = True.
    n_r11 = 2 ** 51
    q_r11 = np.array([1407374883553280, 1757810666157281, 33554432, 0, 2, 26887, 50375, 63604261], dtype=object)
    idx_r11 = np.array([
        [1, -2, -3, -4, -5, -6, -7, -8], [2, 1, -4, 3, -6, 5, 8, -7],
        [3, 4, 1, -2, -7, -8, 5, 6], [4, -3, 2, 1, -8, 7, -6, 5],
        [5, 6, 7, 8, 1, -2, -3, -4], [6, -5, 8, -7, 2, 1, 4, -3],
        [7, -8, -5, 6, 3, -4, 1, 2], [8, 7, -6, -5, 4, 3, -2, 1],
    ])
    O_r11 = np.sign(idx_r11).astype(object) * q_r11[np.abs(idx_r11) - 1]
    T_r11 = O_r11[[1, 3, 0, 4, 6, 7, 2, 5]]
    C_r11 = np.zeros((16, 16), dtype=object)
    for s_b in range(2):
        for a_b in range(2):
            for b_b in range(2):
                for j_b in range(2):
                    C_r11[8 * a_b + 4 * b_b + 2 * s_b + j_b, 8 * s_b + 4 * a_b + 2 * b_b + j_b] = 1
    clk0_r11 = [16 * s_b + k_b for s_b in (0, 1) for k_b in range(8)]
    clk1_r11 = [k_b + 8 for k_b in clk0_r11]
    U_r11_obj = np.zeros((32, 32), dtype=object)
    U_r11_obj[np.ix_(clk1_r11, clk0_r11)] = C_r11 @ np.kron(np.eye(2, dtype=int).astype(object), T_r11)
    U_r11_obj[np.ix_(clk0_r11, clk1_r11)] = n_r11 * C_r11
    U_r11 = (U_r11_obj.astype(np.float64) / float(n_r11)).astype(np.complex128)
    c_r11 = float.fromhex("0x1.f3998f1b1886cp-2")
    rho_r11_rk2 = np.zeros((16, 16), dtype=np.complex128)
    rho_r11_rk2[:2, :2] = np.array([[39.0 / 64.0, c_r11], [c_r11, 25.0 / 64.0]], dtype=np.complex128)
    res_r11_rk2 = eval_comb_full(U_r11, rho_r11_rk2, dS=2, dE=16, proj_S=[P0, P1])
    assert res_r11_rk2["bath_rank_unresolved"] is True

    res["U_dep"] = {
        "unitarity_err": float(np.linalg.norm(U_dep.conj().T @ U_dep - np.eye(10))),
        "depolarizing_marginal_err": max_dep_err,
        "fresh_delta_F": dep_res["fresh_delta_F"],
        "fresh_delta_B": dep_res["fresh_delta_B"],
        "comb_delta_F": dep_res["comb_delta_F"],
        "comb_delta_B": dep_res["comb_delta_B"],
    }
    res["U_backflow"] = {
        "unitarity_err": float(np.linalg.norm(U_bf.conj().T @ U_bf - np.eye(4))),
        "fresh_delta_F": bf_res["fresh_delta_F"],
        "fresh_delta_B": bf_res["fresh_delta_B"],
        "comb_delta_F": bf_res["comb_delta_F"],
        "comb_delta_B_infinite": True,
        "comb_eta_B_worst": bf_res["comb_eta_B_worst"],
    }
    res["markov_reset_interpolation"] = {
        "U_dep": interp_dep,
        "U_backflow": interp_bf,
    }
    res["mixed_bath_tiny_weight_regression"] = mixed_bath_rows
    res["uniform_prior_tiny_outcome_regression"] = {
        "w_2m120_uniform_prior": res_up32["comb_eta_B_uniform_prior"],
        "w_2m120_worst": res_up32["comb_eta_B_worst"],
        "w_2m120_bath_rank_unresolved": res_up32["bath_rank_unresolved"],
        "w_2m120_has_indeterminate_loewner": res_up32["has_indeterminate_loewner"],
        "w_2m120_uniform_prior_unresolved": res_up32["uniform_prior_unresolved"],
        "true_zero_outcome_quarter_uniform_prior": res_up_zq["comb_eta_B_uniform_prior"],
        "true_zero_outcome_zero_uniform_prior": res_up_z0["comb_eta_B_uniform_prior"],
        "cancellation_d1_unresolved": res_up_cancel["uniform_prior_unresolved"],
        "cancellation_d1_is_nan": bool(math.isnan(res_up_cancel["comb_eta_B_uniform_prior"])),
        "cancellation_d1_worst_is_nan": bool(math.isnan(res_up_cancel["comb_eta_B_worst"])),
        "degenerate_subnormal_coord_uniform_prior": res_sub_coord["comb_eta_B_uniform_prior"],
        "degenerate_subnormal_coord_worst": res_sub_coord["comb_eta_B_worst"],
        "degenerate_subnormal_h4_rot_uniform_prior": res_sub_rot["comb_eta_B_uniform_prior"],
        "degenerate_subnormal_h4_rot_worst": res_sub_rot["comb_eta_B_worst"],
        "subnormal_path_app_c_unresolved": res_app_c["uniform_prior_unresolved"],
        "subnormal_path_app_c_worst_is_nan": bool(math.isnan(res_app_c["comb_eta_B_worst"])),
        "dyadic_pure_j4_comb_delta_F": res_j4["comb_delta_F"],
        "near_pure_rank2_bath_rank_unresolved": res_r11_rk2["bath_rank_unresolved"],
    }
    return res


# =============================================================================
# MODULE S6: Autonomous SYM Gauss-Law Comb Quadriad (Models 1-4)
# =============================================================================

def build_d3_boson_fock(Lambda_B: int):
    states = []
    for n2p in range(Lambda_B + 1):
        for n2m in range(Lambda_B + 1 - n2p):
            for n3p in range(Lambda_B + 1 - n2p - n2m):
                for n3m in range(Lambda_B + 1 - n2p - n2m - n3p):
                    states.append((n2p, n2m, n3p, n3m))
    idx = {st: i for i, st in enumerate(states)}
    dB = len(states)
    bs = [np.zeros((dB, dB), dtype=np.complex128) for _ in range(4)]
    q_list = []
    for i, st in enumerate(states):
        q_list.append((st[0] - st[1]) + (st[2] - st[3]))
        for m in range(4):
            if st[m] > 0:
                st2 = list(st)
                st2[m] -= 1
                bs[m][idx[tuple(st2)], i] = math.sqrt(st[m])
    N2 = bs[0].conj().T @ bs[0] + bs[1].conj().T @ bs[1]
    N3 = bs[2].conj().T @ bs[2] + bs[3].conj().T @ bs[3]
    Q_B = (bs[0].conj().T @ bs[0] - bs[1].conj().T @ bs[1]) + (bs[2].conj().T @ bs[2] - bs[3].conj().T @ bs[3])
    return states, q_list, bs, N2, N3, Q_B


def build_d2_boson_pair_fock(Lambda_B: int):
    states = [(np_, nm_) for np_ in range(Lambda_B + 1) for nm_ in range(Lambda_B + 1 - np_)]
    idx = {st: i for i, st in enumerate(states)}
    dB = len(states)
    bp = np.zeros((dB, dB), dtype=np.complex128)
    bm = np.zeros((dB, dB), dtype=np.complex128)
    for i, (np_, nm_) in enumerate(states):
        if np_ > 0:
            bp[idx[(np_ - 1, nm_)], i] = math.sqrt(np_)
        if nm_ > 0:
            bm[idx[(np_, nm_ - 1)], i] = math.sqrt(nm_)
    N_tot = bp.conj().T @ bp + bm.conj().T @ bm
    Q_B = bp.conj().T @ bp - bm.conj().T @ bm
    return states, bp, bm, N_tot, Q_B


def audit_s6_autonomous_sym_comb() -> dict[str, Any]:
    print("[S6] Fixed-background SYM Gauss-law comb quadriad (Models 1-4) & selection-rule controls...")
    _start_loewner_tracker()
    res: dict[str, Any] = {}
    t_dense_21 = [float(x) for x in np.linspace(0.5, 2.5, 21)]

    def summarize_dense_window(
        evals_H: np.ndarray,
        evecs_H: np.ndarray,
        rho_E: np.ndarray,
        dS: int,
        dE: int,
        proj_S: list[np.ndarray],
        t_grid: list[float] = t_dense_21,
        bath_ensemble: tuple[np.ndarray, np.ndarray] | None = None,
        check_ep_margin: bool = False,
    ) -> dict[str, Any]:
        f_l, c_l, cB_l, ew_l, rat_l = [], [], [], [], []
        ep_min_margin = float("inf")
        P0_loc, P1_loc = proj_S[0], proj_S[1]
        d0_loc = int(round(float(np.trace(P0_loc).real)))
        for tv in t_grid:
            U_tv = (evecs_H * np.exp(-1j * tv * evals_H)) @ evecs_H.conj().T
            cr = eval_comb_full(U_tv, rho_E, dS=dS, dE=dE, proj_S=proj_S, bath_ensemble=bath_ensemble)
            assert not cr["bath_rank_unresolved"] and not cr["has_indeterminate_loewner"]
            f_v, c_v = cr["fresh_delta_F"], cr["comb_delta_F"]
            f_l.append(f_v)
            c_l.append(c_v)
            cB_l.append(cr["comb_delta_B"])
            ew_l.append(cr["comb_eta_B_worst"])
            rat_l.append(c_v / max(1e-30, f_v))
            if check_ep_margin:
                E0_loc = cr["Es"][0]
                assert float(np.linalg.norm(E0_loc @ P0_loc - P0_loc @ E0_loc)) < 1e-11
                w_ev_loc = linalg.eigvalsh(herm(P0_loc @ E0_loc @ P0_loc))
                w_od_loc = linalg.eigvalsh(herm(P1_loc @ E0_loc @ P1_loc))
                m_loc = min(float(w_ev_loc[-d0_loc]) - 0.5, 0.5 - float(w_od_loc[-1]))
                ep_min_margin = min(ep_min_margin, m_loc)
        f_arr = np.array(f_l, dtype=np.float64)
        c_arr = np.array(c_l, dtype=np.float64)
        cB_arr = np.array(cB_l, dtype=np.float64)
        ew_arr = np.array(ew_l, dtype=np.float64)
        r_arr = np.array(rat_l, dtype=np.float64)
        f_med = float(np.median(f_arr))
        c_med = float(np.median(c_arr))
        out_dw: dict[str, Any] = {
            "n_grid": len(t_grid),
            "t_min": float(t_grid[0]),
            "t_max": float(t_grid[-1]),
            "fresh_dF_median": f_med,
            "fresh_dF_q25": float(np.percentile(f_arr, 25)),
            "fresh_dF_q75": float(np.percentile(f_arr, 75)),
            "comb_dF_median": c_med,
            "comb_dF_q25": float(np.percentile(c_arr, 25)),
            "comb_dF_q75": float(np.percentile(c_arr, 75)),
            "comb_dB_median": float(np.median(cB_arr)),
            "comb_eta_B_worst_median": float(np.median(ew_arr)),
            "ratio_of_medians": c_med / max(1e-30, f_med),
            "ratio_pointwise_median": float(np.median(r_arr)),
            "ratio_pointwise_q25": float(np.percentile(r_arr, 25)),
            "ratio_pointwise_q75": float(np.percentile(r_arr, 75)),
            "ratio_of_means": float(np.mean(c_arr)) / max(1e-30, float(np.mean(f_arr))),
        }
        if check_ep_margin:
            assert ep_min_margin > 0.40
            out_dw["ep_min_margin"] = float(ep_min_margin)
        return out_dw

    # Shared SU(2) generators for U(2) models
    T_su2 = [
        np.array([[0, 1], [1, 0]], dtype=np.complex128) / math.sqrt(2.0),
        np.array([[0, -1j], [1j, 0]], dtype=np.complex128) / math.sqrt(2.0),
        np.array([[1, 0], [0, -1]], dtype=np.complex128) / math.sqrt(2.0),
    ]
    T_all = [np.eye(2, dtype=np.complex128) / math.sqrt(2.0)] + T_su2

    # -------------------------------------------------------------------------
    # MODEL 1: 256D U(2), D=3 Pure-Fermion + Exact Gauss (W^a = 0)
    # -------------------------------------------------------------------------
    g3 = build_gamma_matrices(3)
    majo8 = build_majorana_fock(8)  # 16 Majoranas on 256D
    dF = 256
    theta = majo8[0:4]
    Theta = majo8[4:8]
    psi = [(majo8[8 + 2 * a] + 1j * majo8[8 + 2 * a + 1]) / math.sqrt(2.0) for a in range(4)]
    psi_dag = [p.conj().T for p in psi]
    Psi = [[[Theta[a], psi[a]], [psi_dag[a], theta[a]]] for a in range(4)]

    # Verify CAR & Cl_4^0 non-commutativity on C^4_probe
    th4 = build_majorana_fock(2)
    Gamma5 = -4.0 * (th4[0] @ th4[1] @ th4[2] @ th4[3])
    assert np.linalg.norm(Gamma5 - Gamma5.conj().T) < 1e-14
    assert np.linalg.norm(Gamma5 @ Gamma5 - np.eye(4)) < 1e-14
    B01 = th4[0] @ th4[1]
    B12 = th4[1] @ th4[2]
    cl4_even_noncomm = float(np.linalg.norm(B01 @ B12 - B12 @ B01))
    assert cl4_even_noncomm > 0.5
    P_ev4 = 0.5 * (np.eye(4, dtype=np.complex128) + Gamma5)
    P_od4 = 0.5 * (np.eye(4, dtype=np.complex128) - Gamma5)

    # Exact SU(2) fermionic Gauss generators G_F^1, G_F^2, G_F^3 on 256D
    Psi_comp = []
    for a in range(4):
        comps = []
        for B in range(4):
            op = np.zeros((dF, dF), dtype=np.complex128)
            for i in range(2):
                for j in range(2):
                    if abs(T_all[B][j, i]) > 1e-15:
                        op += T_all[B][j, i] * Psi[a][i][j]
            comps.append(op)
        Psi_comp.append(comps)
    G_F = []
    for A in range(1, 4):
        op = np.zeros((dF, dF), dtype=np.complex128)
        for B in range(1, 4):
            for C in range(1, 4):
                comm = T_all[A] @ T_all[B] - T_all[B] @ T_all[A]
                f_val = (-1j * np.trace(comm @ T_all[C])).real
                if abs(f_val) > 1e-15:
                    for a in range(4):
                        op += 0.5j * f_val * (Psi_comp[a][B] @ Psi_comp[a][C])
        G_F.append(herm(op))

    # Verify exact SU(2) Lie algebra [G_F^1, G_F^2] = -i f_{123} G_F^3 matching G = +i[X,Pi] + (1/2){Psi,Psi}
    su2_f123 = (-1j * np.trace((T_su2[0] @ T_su2[1] - T_su2[1] @ T_su2[0]) @ T_su2[2])).real
    gauss_lie_err = float(np.linalg.norm((G_F[0] @ G_F[1] - G_F[1] @ G_F[0]) + 1j * su2_f123 * G_F[2]))
    assert gauss_lie_err < 1e-12
    # Verify exact (1,2) block alignment: G_{F,12} = (G_F^1 - i G_F^2)/sqrt(2) = sum_a (Theta_a - theta_a) psi_a
    G_F_12_direct = sum((Theta[a] - theta[a]) @ psi[a] for a in range(4))
    assert float(np.linalg.norm((G_F[0] - 1j * G_F[1]) / math.sqrt(2.0) - G_F_12_direct)) < 1e-13
    # Check [Gamma5_full, G_F^3] = 0 (residual U(1) gauge invariance of probe chirality!)
    Gamma5_full = np.kron(Gamma5, np.eye(64, dtype=np.complex128))
    u1_gauge_inv_err = float(np.linalg.norm(Gamma5_full @ G_F[2] - G_F[2] @ Gamma5_full))
    assert u1_gauge_inv_err < 1e-13

    H_4F_unit = herm(0.5 * (G_F[0] @ G_F[0] + G_F[1] @ G_F[1]))
    a2_m1, a3_m1, g_ym = 0.6, 0.4, 1.0

    # Symmetry-protection check in Dirac sea vs 1-particle-hole excited manifold at r = 5
    # Direct expansion of +(g/2) Tr(Psi^T gamma^I [X^I, Psi]) gives H_F^off = -psi^dag M_F(r) psi
    M_sym = g_ym * (5.0 * g3[0] - a2_m1 * g3[1] - a3_m1 * g3[2])
    H_off_sym = -sum(
        M_sym[a, b] * (psi_dag[a] @ psi[b])
        for a in range(4) for b in range(4) if abs(M_sym[a, b]) > 1e-15
    )
    e_off, V_off = linalg.eigh(herm(H_off_sym[:16, :16]))
    E0_off = e_off[0]
    w_off_val = -0.5 * E0_off
    P_vac_16 = V_off[:, np.abs(e_off - E0_off) < 1e-10]
    P_vac_16 = P_vac_16 @ P_vac_16.conj().T
    P_ph_16 = V_off[:, np.abs(e_off - (E0_off + 2.0 * w_off_val)) < 1e-10]
    P_ph_16 = P_ph_16 @ P_ph_16.conj().T
    P_ev_256 = np.kron(P_ev4, np.eye(64, dtype=np.complex128))
    P_od_256 = np.kron(P_od4, np.eye(64, dtype=np.complex128))
    P_vac_256 = np.kron(np.eye(16, dtype=np.complex128), P_vac_16)
    P_ph_256 = np.kron(np.eye(16, dtype=np.complex128), P_ph_16)
    norm_flip_vac = float(np.linalg.norm(P_od_256 @ P_vac_256 @ H_4F_unit @ P_vac_256 @ P_ev_256))
    norm_flip_ph = float(np.linalg.norm(P_od_256 @ P_ph_256 @ H_4F_unit @ P_ph_256 @ P_ev_256))
    # Basis-invariant 1-ph eigenspace two-step transition norm (Proposition 3 hypothesis (ii) on Model 1)
    norm_prop3_2step_r5 = float(np.linalg.norm(
        (P_ev_256 @ P_ph_256) @ H_4F_unit @ (P_od_256 @ P_ph_256) @ H_4F_unit @ (P_ev_256 @ P_vac_256),
        ord=2,
    ))
    exact_1ph_gap_r5 = float(2.0 * w_off_val)
    assert abs(exact_1ph_gap_r5 - 2.0 * g_ym * math.sqrt(25.0 + a2_m1 ** 2 + a3_m1 ** 2)) < 1e-12
    assert norm_flip_vac < 1e-13
    assert norm_flip_ph > 1.0
    assert norm_prop3_2step_r5 > 2.5

    # Non-real Hermitian background perturbation breaking Pi^T = Pi (Proposition 2(b)-(c) audit):
    # (1) Model 1 perturbation delta M_F = kappa * i * gamma^1 gamma^2 (breaks Pi^T = Pi -> opens 1st-order flip);
    # (2) Commuting non-real Hermitian counterexample M = 5*gamma^1 + 0.5*i*gamma^2 gamma^3 (preserves Pi^T = Pi below gap);
    # (3) Physical D=9 BMN fermion mass term from Eq. (18): M_BMN = g r gamma^9 + (i mu / 4) gamma^{123} (breaks Pi^T = Pi);
    # (4) Physical D=3, j=1 fuzzy-sphere background with imaginary antisymmetric J^y (breaks Pi^T = Pi).
    kappa_im = 1.0
    M_nonreal = M_sym + kappa_im * (1j * (g3[0] @ g3[1]))
    assert float(np.linalg.norm(M_nonreal - M_nonreal.conj().T)) < 1e-14
    assert float(np.linalg.norm(M_nonreal - M_nonreal.T)) > 1.0
    e_nr1, V_nr1 = linalg.eigh(herm(M_nonreal))
    Pi_nr = V_nr1[:, e_nr1 < 0.0] @ V_nr1[:, e_nr1 < 0.0].conj().T
    pi_nonreal_asym_norm = float(np.linalg.norm(Pi_nr - Pi_nr.T))
    H_off_nr = -sum(
        M_nonreal[a, b] * (psi_dag[a] @ psi[b])
        for a in range(4) for b in range(4) if abs(M_nonreal[a, b]) > 1e-15
    )
    e_off_nr, V_off_nr = linalg.eigh(herm(H_off_nr[:16, :16]))
    P_vac_nr_16 = V_off_nr[:, np.abs(e_off_nr - e_off_nr[0]) < 1e-10]
    P_vac_nr_16 = P_vac_nr_16 @ P_vac_nr_16.conj().T
    P_vac_nr_256 = np.kron(np.eye(16, dtype=np.complex128), P_vac_nr_16)
    norm_flip_vac_nonreal = float(np.linalg.norm(P_od_256 @ P_vac_nr_256 @ H_4F_unit @ P_vac_nr_256 @ P_ev_256))
    assert pi_nonreal_asym_norm > 0.1
    assert norm_flip_vac_nonreal > 0.1

    # (2) Commuting non-real counterexample (shows real M_F is sufficient, while Pi^T = Pi is exact iff)
    M_comm_nr = 5.0 * g3[0] + 0.5j * (g3[1] @ g3[2])
    assert float(np.linalg.norm(M_comm_nr - M_comm_nr.conj().T)) < 1e-14
    assert float(np.linalg.norm(M_comm_nr - M_comm_nr.T)) > 0.5
    e_cnr, V_cnr = linalg.eigh(herm(M_comm_nr))
    Pi_cnr = V_cnr[:, e_cnr < 0.0] @ V_cnr[:, e_cnr < 0.0].conj().T
    pi_comm_nonreal_asym_norm = float(np.linalg.norm(Pi_cnr - Pi_cnr.T))
    assert pi_comm_nonreal_asym_norm < 1e-14

    # (3) Physical D=9 BMN fermion mass term (mu=3, r=5, g=1, SO(6) axis gamma^9, + sign matching Thm 3(d) & S1)
    g9_s6 = build_gamma_matrices(9)
    g123_9 = g9_s6[0] @ g9_s6[1] @ g9_s6[2]
    M_bmn_phys = 5.0 * g9_s6[8] + (0.25j * 3.0) * g123_9
    assert float(np.linalg.norm(M_bmn_phys - M_bmn_phys.conj().T)) < 1e-14
    e_bp, V_bp = linalg.eigh(herm(M_bmn_phys))
    Pi_bp = V_bp[:, e_bp < 0.0] @ V_bp[:, e_bp < 0.0].conj().T
    pi_bmn_phys_asym_norm = float(np.linalg.norm(Pi_bp - Pi_bp.T))
    assert pi_bmn_phys_asym_norm > 0.4

    # (4) Multi-color Gauss selection-rule audit (Ref 1 §6 & Ref 2 §4):
    #     (a) Physical D=3, j=1 fuzzy-sphere background (J^y, J^z at r=5):
    #         Total spin x color transpose ||Pi - Pi^T||_F = 0.5469 is COLOR-GAUGE-DEPENDENT
    #         (vanishes to <1e-14 under U_c = exp(+i*pi*J_z/2)), whereas the color-gauge-invariant
    #         spin-only partial transpose ||Pi - Pi^{T_spin}||_F = 0.053386 is strictly invariant!
    #     (b) Two-color (N_BH=2) REAL-SYMMETRIC non-commuting background (A^2=sigma_x, A^3=sigma_z, r=5):
    #         Total transpose ||C - C^T||_F = 0 identically, yet spin-only partial transpose
    #         ||C - C^{T_spin}||_F = sqrt(2)*(1 - 5/sqrt(29)) = 0.101149 > 0 opens a genuine
    #         even-total-parity, gauge-neutral physical Gauss transition (-0.025287, or -0.001011 with r^-2)
    #         in the 18-mode Fock space, whereas commuting A^2 = A^3 = sigma_z gives 0 (<1e-15).
    _, J2_f3, J3_f3 = build_su2_generators(1.0)
    M_fuzzy_phys = 5.0 * np.kron(g3[0], np.eye(3, dtype=np.complex128)) - (
        np.kron(g3[1], J2_f3) + np.kron(g3[2], J3_f3)
    )
    assert float(np.linalg.norm(M_fuzzy_phys - M_fuzzy_phys.conj().T)) < 1e-14
    e_fp, V_fp = linalg.eigh(herm(M_fuzzy_phys))
    Pi_fp = V_fp[:, e_fp < 0.0] @ V_fp[:, e_fp < 0.0].conj().T
    pi_fuzzy_phys_asym_norm = float(np.linalg.norm(Pi_fp - Pi_fp.T))
    Pi_fp_spinT = Pi_fp.reshape(4, 3, 4, 3).transpose(2, 1, 0, 3).reshape(12, 12)
    pi_fuzzy_spin_partial_norm = float(np.linalg.norm(Pi_fp - Pi_fp_spinT))
    U_col_f3 = linalg.expm(1j * (0.5 * math.pi) * J3_f3)
    U_sc_f3 = np.kron(np.eye(4, dtype=np.complex128), U_col_f3)
    Pi_fp_rot = herm(U_sc_f3 @ Pi_fp @ U_sc_f3.conj().T)
    pi_fuzzy_rot_full_norm = float(np.linalg.norm(Pi_fp_rot - Pi_fp_rot.T))
    Pi_fp_rot_spinT = Pi_fp_rot.reshape(4, 3, 4, 3).transpose(2, 1, 0, 3).reshape(12, 12)
    pi_fuzzy_rot_spin_partial_norm = float(np.linalg.norm(Pi_fp_rot - Pi_fp_rot_spinT))
    assert pi_fuzzy_phys_asym_norm > 0.3
    assert pi_fuzzy_rot_full_norm < 1e-13
    assert abs(pi_fuzzy_spin_partial_norm - pi_fuzzy_rot_spin_partial_norm) < 1e-13
    assert abs(pi_fuzzy_spin_partial_norm - 0.05338593) < 1e-6

    # (b) Two-color (N_BH=2, D=3) real-symmetric non-commuting Gauss witness (18-mode sparse Fock)
    I2_mc = np.eye(2, dtype=np.complex128)
    X2_mc = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    Y2_mc = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    Z2_mc = np.diag([1.0, -1.0]).astype(np.complex128)
    g1_mc, g2_mc, g3_mc = np.kron(Z2_mc, I2_mc), np.kron(X2_mc, Z2_mc), np.kron(X2_mc, X2_mc)
    M_2c_nc = 5.0 * np.kron(g1_mc, I2_mc) - np.kron(g2_mc, X2_mc) - np.kron(g3_mc, Z2_mc)
    M_2c_cm = 5.0 * np.kron(g1_mc, I2_mc) - np.kron(g2_mc, Z2_mc) - np.kron(g3_mc, Z2_mc)
    assert float(np.linalg.norm(M_2c_nc - M_2c_nc.T)) < 1e-14
    e_2nc, V_2nc = linalg.eigh(herm(M_2c_nc))
    occ_2nc = V_2nc[:, e_2nc > 0.0]
    C_2nc = occ_2nc @ occ_2nc.conj().T
    C_2nc_spinT = C_2nc.reshape(4, 2, 4, 2).transpose(2, 1, 0, 3).reshape(8, 8)
    two_color_full_trans_norm = float(np.linalg.norm(C_2nc - C_2nc.T))
    two_color_spin_trans_norm = float(np.linalg.norm(C_2nc - C_2nc_spinT))
    assert two_color_full_trans_norm < 1e-14
    assert abs(two_color_spin_trans_norm - math.sqrt(2.0) * (1.0 - 5.0 / math.sqrt(29.0))) < 1e-12
    e_2cm, V_2cm = linalg.eigh(herm(M_2c_cm))
    occ_2cm = V_2cm[:, e_2cm > 0.0]
    C_2cm = occ_2cm @ occ_2cm.conj().T
    C_2cm_spinT = C_2cm.reshape(4, 2, 4, 2).transpose(2, 1, 0, 3).reshape(8, 8)
    two_color_comm_spin_trans_norm = float(np.linalg.norm(C_2cm - C_2cm_spinT))
    assert two_color_comm_spin_trans_norm < 1e-14

    # Sparse 18-mode Fock evaluation of V_G = (1/2) sum_i {F_i, F_i^dag} on |0000000000> -> |0100000001>
    ann_8 = []
    for k_m in range(8):
        op_k = np.array([[1.0]], dtype=np.complex128)
        for j_m in range(8):
            fac = Z2_mc if j_m < k_m else (0.5 * (X2_mc + 1j * Y2_mc) if j_m == k_m else I2_mc)
            op_k = np.kron(op_k, fac)
        ann_8.append(op_k)

    def _eval_2color_fock_gauss(occ_orbs: np.ndarray) -> float:
        sea_v = np.zeros(256, dtype=np.complex128)
        sea_v[0] = 1.0
        for orb in occ_orbs.T:
            nxt = np.zeros(256, dtype=np.complex128)
            for v_c, a_op in zip(orb, ann_8):
                if abs(v_c) > 1e-15:
                    nxt += v_c * (a_op.conj().T @ sea_v)
            sea_v = nxt
        assert abs(float(np.linalg.norm(sea_v)) - 1.0) < 1e-12

        def _maj10(n_idx: int, basis_int: int) -> tuple[int, complex]:
            mode_i, is_y = divmod(n_idx, 2)
            mask_b = 1 << (9 - mode_i)
            sign_b = -1.0 if ((basis_int >> (10 - mode_i)).bit_count() & 1) else 1.0
            if is_y:
                ph_b = 1j if not (basis_int & mask_b) else -1j
            else:
                ph_b = 1.0 + 0.0j
            return basis_int ^ mask_b, sign_b * ph_b / math.sqrt(2.0)

        def _apply_F2(i_col: int, basis_int: int, adjoint: bool) -> dict[int, np.ndarray]:
            out_d: dict[int, np.ndarray] = {}
            par = -1.0 if (basis_int.bit_count() & 1) else 1.0
            for al in range(4):
                for j_col in range(2):
                    base_m = 4 + 4 * al
                    if i_col == j_col:
                        terms_m = [(base_m + i_col, 1.0 + 0.0j), (al, -1.0 + 0.0j)]
                    else:
                        terms_m = [
                            (base_m + 2, (1.0 / math.sqrt(2.0)) + 0.0j),
                            (base_m + 3, (1j if i_col < j_col else -1j) / math.sqrt(2.0)),
                        ]
                    st_v = (ann_8[2 * al + j_col].conj().T if adjoint else ann_8[2 * al + j_col]) @ sea_v
                    for n_m, c_m in terms_m:
                        k_b, amp_b = _maj10(n_m, basis_int)
                        fac_b = (-par * c_m.conjugate()) if adjoint else (par * c_m)
                        if k_b in out_d:
                            out_d[k_b] = out_d[k_b] + fac_b * amp_b * st_v
                        else:
                            out_d[k_b] = fac_b * amp_b * st_v
            return out_d

        val_c = 0.0j
        for use_adj in (False, True):
            for i_col in range(2):
                bra_d = _apply_F2(i_col, 257, use_adj)
                ket_d = _apply_F2(i_col, 0, use_adj)
                for k_b in bra_d.keys() & ket_d.keys():
                    val_c += 0.5 * complex(np.vdot(bra_d[k_b], ket_d[k_b]))
        assert abs(val_c.imag) < 1e-13
        return float(val_c.real)

    two_color_fock_gauss_elem = _eval_2color_fock_gauss(occ_2nc)
    two_color_comm_fock_gauss_elem = _eval_2color_fock_gauss(occ_2cm)
    assert abs(two_color_fock_gauss_elem - (-0.02528730844396738)) < 1e-10
    assert abs(two_color_comm_fock_gauss_elem) < 1e-14

    # Uniform r-independent Proposition 3 transition-strength verification on Model 1 across r in [3..200, inf]:
    # Under O(r) in SO(4) rotating M_hat(r) = O(r) gamma^1 O(r)^T, H_4F_unit and (P_ev, P_od) are invariant,
    # proving analytically that ||L_{1-ph}(r)||_op = 2*sqrt(2) and W_{1-ph}(r) = Tr_E[(I x rho_E) L^dag L] has
    # constant spectrum (0, 0, 3, 3) (uniform lower bound m_* = 3.0) for ALL r > 0!
    m1_prop3_uniform_rows = []
    for r_chk in (3.0, 5.0, 12.0, 20.0, 40.0, 80.0, 200.0, float("inf")):
        if math.isfinite(r_chk):
            M_hat_r = (r_chk * g3[0] - a2_m1 * g3[1] - a3_m1 * g3[2]) / math.sqrt(r_chk ** 2 + a2_m1 ** 2 + a3_m1 ** 2)
        else:
            M_hat_r = g3[0].copy()
        H_hat_r = -sum(
            M_hat_r[a, b] * (psi_dag[a] @ psi[b])
            for a in range(4) for b in range(4) if abs(M_hat_r[a, b]) > 1e-15
        )
        eh_r, Vh_r = linalg.eigh(herm(H_hat_r[:16, :16]))
        Pv_16 = Vh_r[:, np.abs(eh_r - eh_r[0]) < 1e-10]
        psi_v_r = Pv_16[:, 0]
        Pv_16 = Pv_16 @ Pv_16.conj().T
        Pph_16 = Vh_r[:, np.abs(eh_r - (eh_r[0] + 2.0)) < 1e-10]
        Pph_16 = Pph_16 @ Pph_16.conj().T
        Pv_256 = np.kron(np.eye(16, dtype=np.complex128), Pv_16)
        Pph_256 = np.kron(np.eye(16, dtype=np.complex128), Pph_16)
        nv_r = float(np.linalg.norm(P_od_256 @ Pv_256 @ H_4F_unit @ Pv_256 @ P_ev_256))
        L_r = (P_ev_256 @ Pph_256) @ H_4F_unit @ (P_od_256 @ Pph_256) @ H_4F_unit @ (P_ev_256 @ Pv_256)
        nL_r = float(np.linalg.norm(L_r, ord=2))
        rhoE_r = np.kron(np.eye(4, dtype=np.complex128) / 4.0, np.outer(psi_v_r, psi_v_r.conj()))
        LdagL_r = L_r.conj().T @ L_r
        W_4 = np.trace((np.kron(np.eye(4, dtype=np.complex128), rhoE_r) @ LdagL_r).reshape(4, 64, 4, 64), axis1=1, axis2=3)
        w_W4 = [float(x) for x in linalg.eigvalsh(herm(W_4))]
        assert nv_r < 1e-13
        assert abs(nL_r - 2.0 * math.sqrt(2.0)) < 1e-12
        assert max(abs(w_W4[i] - tgt) for i, tgt in enumerate((0.0, 0.0, 3.0, 3.0))) < 1e-11
        m1_prop3_uniform_rows.append({
            "r": None if not math.isfinite(r_chk) else r_chk,
            "dirac_sea_flip_norm": nv_r,
            "L_1ph_op_norm": nL_r,
            "bath_weighted_eigs": w_W4,
            "m_star_max_eig": w_W4[-1],
        })

    # Operator-level parity-superselection-consistent probe x BH cross-bilinear audit (matching Lean `opCrossBilinear_even_sector_witness`):
    # Construct graded 16D Majoranas M_hat_a = M_a x I_4 and Theta_hat_b = Gamma5 x M_b with {M_hat_a, Theta_hat_b} = 0.
    M_jw = [math.sqrt(2.0) * th4[a] for a in range(4)]
    I4_c = np.eye(4, dtype=np.complex128)
    M_probe16 = [np.kron(M_jw[a], I4_c) for a in range(4)]
    Th_bh16 = [np.kron(Gamma5, M_jw[b]) for b in range(4)]
    Gamma5_probe16 = np.kron(Gamma5, I4_c)
    Gamma5_tot16 = np.kron(Gamma5, Gamma5)
    v_exc = np.array([1.0, 1j, 0.0, 0.0], dtype=np.complex128) / math.sqrt(2.0)
    Pi_exc = np.outer(v_exc, v_exc.conj())
    S_op16 = np.zeros((16, 16), dtype=np.complex128)
    for a in range(4):
        for b in range(4):
            C_ab16 = -(M_probe16[a] @ Th_bh16[b] - M_probe16[b] @ Th_bh16[a])
            S_op16 += Pi_exc[b, a] * C_ab16
    op_tot_parity_comm_err = float(np.linalg.norm(Gamma5_tot16 @ S_op16 - S_op16 @ Gamma5_tot16))
    op_probe_parity_anti_err = float(np.linalg.norm(Gamma5_probe16 @ S_op16 + S_op16 @ Gamma5_probe16))
    P_tot_ev16 = 0.5 * (np.eye(16, dtype=np.complex128) + Gamma5_tot16)
    P_pr_pl16 = 0.5 * (np.eye(16, dtype=np.complex128) + Gamma5_probe16)
    P_pr_mi16 = 0.5 * (np.eye(16, dtype=np.complex128) - Gamma5_probe16)
    S_even_flip16 = P_pr_mi16 @ P_tot_ev16 @ S_op16 @ P_tot_ev16 @ P_pr_pl16
    op_even_sector_entry = float(S_even_flip16[2 * 4 + 1, 0 * 4 + 3].real)
    assert op_tot_parity_comm_err < 1e-14
    assert op_probe_parity_anti_err < 1e-14
    assert abs(op_even_sector_entry - (-2.0)) < 1e-13

    # Radial scan (pre-specified 21-pt dense window [0.5, 2.5] median/IQR + legacy 3-pt {1.1,1.7,2.3})
    # + floor-protected rigidity sweeps (M1(b)) + floor-regularized defect (M9) + ill-conditioned audit
    m1_r_scan = []
    floor_rigidity_m1 = None
    m1_floor_sweeps: dict[str, Any] = {}
    m1_floor_reg_scan: list[dict[str, float]] = []
    m1_prop1c_memory_check: list[dict[str, float]] = []
    m1_postselected_bath_audit: list[dict[str, float]] = []
    m1_floor_reg_21pt_r20: dict[str, Any] = {}
    ill_cond_audit_m1 = None
    m1_short_window_grid = np.linspace(0.5, 2.5, 9)
    m1_short_window_summary: dict[str, Any] = {}
    for rv in [1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0]:
        M_mat = g_ym * (rv * g3[0] - a2_m1 * g3[1] - a3_m1 * g3[2])
        H_off_256 = -sum(
            M_mat[a, b] * (psi_dag[a] @ psi[b])
            for a in range(4) for b in range(4) if abs(M_mat[a, b]) > 1e-15
        )
        e_o_loc, V_o = linalg.eigh(herm(H_off_256[:16, :16]))
        psi_vac = V_o[:, 0]
        rho_bath = np.kron(np.eye(4, dtype=np.complex128) / 4.0, np.outer(psi_vac, psi_vac.conj()))
        bath_ens_m1 = (np.full(4, 0.25, dtype=np.float64), np.kron(np.eye(4, dtype=np.complex128), psi_vac[:, None]))
        H_eff = herm(H_off_256 + (1.0 / (rv ** 2)) * H_4F_unit)
        evals_H, evecs_H = linalg.eigh(H_eff)
        f_list, c_list, cB_list, etaW_list, etaU_list, fj_list, cj_list = [], [], [], [], [], [], []
        for tv in [1.1, 1.7, 2.3]:
            U_t = (evecs_H * np.exp(-1j * tv * evals_H)) @ evecs_H.conj().T
            cr = eval_comb_full(U_t, rho_bath, dS=4, dE=64, proj_S=[P_ev4, P_od4], bath_ensemble=bath_ens_m1)
            assert not cr["bath_rank_unresolved"] and not cr["has_indeterminate_loewner"]
            f_list.append(cr["fresh_delta_F"])
            c_list.append(cr["comb_delta_F"])
            cB_list.append(cr["comb_delta_B"])
            etaW_list.append(cr["comb_eta_B_worst"])
            etaU_list.append(cr["comb_eta_B_uniform_prior"])
            fj_list.append(cr["fresh_joint_eps"])
            cj_list.append(cr["comb_joint_eps"])
            if rv in (3.0, 20.0) and abs(tv - 1.7) < 1e-12:
                # Direct post-selected excited-bath weight audit on worst-case comb maximizer (branch 0):
                E0_ps, A01_ps = cr["Es"][0], cr["A_ret"][0][1]
                wE_ps, VE_ps = linalg.eigh(herm(E0_ps))
                inv_s = 1.0 / np.sqrt(wE_ps)
                M_ps = (inv_s[:, None] * (VE_ps.conj().T @ A01_ps @ VE_ps)) * inv_s[None, :]
                _, VM_ps = linalg.eigh(herm(M_ps))
                psi_max = VE_ps @ (inv_s * VM_ps[:, -1])
                psi_max = psi_max / float(np.linalg.norm(psi_max))
                p0_ps = float((psi_max.conj() @ E0_ps @ psi_max).real)
                rho_in_ps = np.kron(np.outer(psi_max, psi_max.conj()), rho_bath)
                P0_256 = np.kron(P_ev4, np.eye(64, dtype=np.complex128))
                out_ps = P0_256 @ U_t @ rho_in_ps @ U_t.conj().T @ P0_256
                rho_E_post = herm(np.trace(out_ps.reshape(4, 64, 4, 64), axis1=0, axis2=2) / p0_ps)
                w_gap_loc = -0.5 * e_o_loc[0]
                Pv_loc16 = np.outer(psi_vac, psi_vac.conj())
                P1ph_loc16 = V_o[:, np.abs(e_o_loc - (e_o_loc[0] + 2.0 * w_gap_loc)) < 1e-10]
                P1ph_loc16 = P1ph_loc16 @ P1ph_loc16.conj().T
                w_vac_post = float(np.trace(np.kron(np.eye(4, dtype=np.complex128), Pv_loc16) @ rho_E_post).real)
                w_1ph_post = float(np.trace(np.kron(np.eye(4, dtype=np.complex128), P1ph_loc16) @ rho_E_post).real)
                assert w_1ph_post > 0.99
                m1_postselected_bath_audit.append({
                    "r": rv,
                    "t": tv,
                    "p0_worst_branch0": p0_ps,
                    "postselected_1ph_weight": w_1ph_post,
                    "postselected_ground_vac_weight": max(0.0, w_vac_post),
                })
            if rv in (3.0, 5.0, 10.0, 12.0, 20.0) and abs(tv - 1.7) < 1e-12:
                # Floor-protected rigidity sweep on symmetric EPE instrument across p_min
                U_half_m1 = (evecs_H * np.exp(-1j * (0.5 * tv) * evals_H)) @ evecs_H.conj().T
                m1_floor_sweeps[f"r_{int(rv)}"] = eval_floor_rigidity_sweep(
                    U_half_m1, rho_bath, dS=4, dE=64, proj_S=[P_ev4, P_od4], bath_ensemble=bath_ens_m1
                )
                # Floor-regularized relative defect via primal-dual certified Hermitian S-lemma
                Es_loc, Afr_loc, Aret_loc = cr["Es"], cr["A_fr"], cr["A_ret"]
                row_reg: dict[str, float] = {"r": rv, "t": tv, "min_effect_eig": cr["min_effect_eig"]}
                for pm_lbl, pm_v in [("p0p01", 1e-2), ("p0p001", 1e-3)]:
                    fr_certs = [certify_floor_regularized_loewner_ratio(Afr_loc[x][1 - x], Es_loc[x], pm_v) for x in range(2)]
                    cb_certs = [certify_floor_regularized_loewner_ratio(Aret_loc[x][1 - x], Es_loc[x], pm_v) for x in range(2)]
                    for cc in fr_certs + cb_certs:
                        assert cc["status"] in ("primal_dual_certified", "unconstrained"), f"Uncertified floor S-lemma: {cc}"
                        assert cc["rel_gap"] < 1e-8, f"Floor S-lemma primal-dual gap too large: {cc}"
                    fr_reg = max(c["ratio"] for c in fr_certs)
                    cb_reg = max(c["ratio"] for c in cb_certs)
                    row_reg[f"fresh_reg_{pm_lbl}"] = fr_reg
                    row_reg[f"comb_reg_{pm_lbl}"] = cb_reg
                    row_reg[f"ratio_reg_{pm_lbl}"] = cb_reg / max(1e-30, fr_reg)
                    row_reg[f"max_rel_gap_{pm_lbl}"] = max(c["rel_gap"] for c in fr_certs + cb_certs)
                m1_floor_reg_scan.append(row_reg)
                # Direct Proposition 1(c) numeric relative memory check mu_rel^(B) at r=3, 20
                if rv in (3.0, 20.0):
                    mu_B_vals = []
                    for x in range(2):
                        wEx, VEx = linalg.eigh(herm(Es_loc[x]))
                        inv_s = 1.0 / np.sqrt(wEx)
                        diff_B = herm(Aret_loc[1 - x][x] - Afr_loc[1 - x][x])
                        M_diff = (inv_s[:, None] * (VEx.conj().T @ diff_B @ VEx)) * inv_s[None, :]
                        mu_B_vals.append(float(np.max(np.abs(linalg.eigvalsh(herm(M_diff))))))
                    mu_B_val = max(mu_B_vals)
                    lam_m1 = cr["min_effect_eig"]
                    c_mem = max(0.0, 1.0 - lam_m1 - mu_B_val)
                    eta_lb = c_mem / (1.0 + c_mem) if c_mem > 0.0 else 0.0
                    assert cr["comb_eta_B_worst"] >= eta_lb - 1e-10
                    m1_prop1c_memory_check.append({
                        "r": rv,
                        "t": tv,
                        "lambda_min": lam_m1,
                        "mu_rel_B": mu_B_val,
                        "prop1c_eta_B_lower_bound": eta_lb,
                        "actual_eta_B_comb": cr["comb_eta_B_worst"],
                    })
            if rv == 20.0 and tv == 1.1:
                tol_sens = {}
                A_ret_m1 = cr["A_ret"]
                A_fr_m1 = cr["A_fr"]
                Es_m1 = cr["Es"]
                for t_val in (1e-14, 1e-13, 1e-12):
                    c_fr = [certify_loewner_ratio(A_fr_m1[x][1 - x], Es_m1[x], tol=t_val) for x in range(2)]
                    c_cb = [certify_loewner_ratio(A_ret_m1[x][1 - x], Es_m1[x], tol=t_val) for x in range(2)]
                    c_et = [
                        certify_loewner_ratio(A_ret_m1[1 - x][x], A_ret_m1[0][x] + A_ret_m1[1][x], tol=t_val)
                        for x in range(2)
                    ]
                    tol_sens[f"tol_{t_val:.0e}"] = {
                        "fresh_dF": max(c["ratio"] for c in c_fr),
                        "comb_dF": max(c["ratio"] for c in c_cb),
                        "comb_eta_B_worst": max(c["ratio"] for c in c_et),
                        "max_cond_E": max(c["cond_E"] for c in c_cb),
                        "min_lambda_E": min(c["lambda_min_E"] for c in c_cb),
                        "max_loewner_residual_comb": max(c["loewner_residual"] for c in c_cb),
                        "max_mixed_eps_num_comb": max(c["mixed_eps_num"] for c in c_cb),
                        "status_comb": c_cb[0]["status"],
                    }
                ill_cond_audit_m1 = {
                    "r": rv,
                    "t": tv,
                    "threshold_sensitivity": tol_sens,
                }
            if rv == 5.0 and tv == 1.7:
                E0_s, E1_s = cr["Es"]
                # Verify both commutativity AND spectral block separation (E_0|_{P_ev} > 1/2, E_0|_{P_od} <= 1/2)
                # justifying why pure evolve-then-project has P_0^{(1/2)} = P_0 identically
                assert float(np.linalg.norm(E0_s @ P_ev4 - P_ev4 @ E0_s)) < 1e-12
                w_ev_blk = linalg.eigvalsh(herm(P_ev4 @ E0_s @ P_ev4))
                w_od_blk = linalg.eigvalsh(herm(P_od4 @ E0_s @ P_od4))
                assert float(w_ev_blk[2]) > 0.5 and float(w_od_blk[-1]) <= 0.5
                A_fr = cr["A_fr"]
                eps_F_add = max(float(np.max(linalg.eigvalsh(A_fr[0][1]))), float(np.max(linalg.eigvalsh(A_fr[1][0]))))
                eps_B_add = eps_F_add
                rho_test = np.eye(4, dtype=np.complex128) / 4.0
                P_ind = spectral_indicator(E0_s, 0.5)
                wE_b, VE_b = linalg.eigh(herm(rho_bath))
                sig0_s = np.zeros((4, 4), dtype=np.complex128)
                sig1_s = np.zeros((4, 4), dtype=np.complex128)
                for kk in range(len(wE_b)):
                    if wE_b[kk] <= 1e-15:
                        continue
                    vk = VE_b[:, kk]
                    rho_in = np.kron(rho_test, np.outer(vk, vk.conj()))
                    out = U_t @ rho_in @ U_t.conj().T
                    out4 = out.reshape(4, 64, 4, 64)
                    red_tot = np.trace(out4, axis1=1, axis2=3)
                    sig0_s += wE_b[kk] * (P_ev4 @ red_tot @ P_ev4)
                    sig1_s += wE_b[kk] * (P_od4 @ red_tot @ P_od4)
                phi_s = sig0_s + sig1_s
                comp0_s = P_ind @ phi_s @ P_ind
                p0_s = float(np.trace(sig0_s).real)
                q0_s = float(np.trace(comp0_s).real)
                lhs_fl = trace_norm(sig0_s / p0_s - comp0_s / q0_s)
                p_min = 0.45
                alpha_fl = eps_F_add / (0.5 * p_min)
                beta_fl = eps_B_add / (0.5 * p_min)
                rhs_fl = 2.0 * math.sqrt(alpha_fl) + beta_fl + max(alpha_fl, beta_fl)
                assert lhs_fl <= rhs_fl + 1e-10
                floor_rigidity_m1 = {
                    "r": rv,
                    "t": tv,
                    "min_effect_eig": cr["min_effect_eig"],
                    "eps_F_add": eps_F_add,
                    "p_min": p_min,
                    "p0_actual": p0_s,
                    "lhs_trace_dist": lhs_fl,
                    "rhs_floor_bound": rhs_fl,
                }
        dense_m1 = summarize_dense_window(
            evals_H, evecs_H, rho_bath, dS=4, dE=64, proj_S=[P_ev4, P_od4],
            bath_ensemble=bath_ens_m1, check_ep_margin=True,
        )
        if rv == 20.0:
            # Matched 21-point window floor-regularized S-lemma comparison at r = 20 (Ref 1 §5.2 & Ref 2 §6)
            reg_21_by_p: dict[str, list[float]] = {"p0p001": [], "p0p01": []}
            reg_21_max_gap = 0.0
            for tv in t_dense_21:
                U_21 = (evecs_H * np.exp(-1j * float(tv) * evals_H)) @ evecs_H.conj().T
                cr_21 = eval_comb_full(U_21, rho_bath, dS=4, dE=64, proj_S=[P_ev4, P_od4], bath_ensemble=bath_ens_m1)
                Es_21, Afr_21, Aret_21 = cr_21["Es"], cr_21["A_fr"], cr_21["A_ret"]
                for pm_lbl, pm_v in [("p0p001", 1e-3), ("p0p01", 1e-2)]:
                    fr_c = [certify_floor_regularized_loewner_ratio(Afr_21[x][1 - x], Es_21[x], pm_v) for x in range(2)]
                    cb_c = [certify_floor_regularized_loewner_ratio(Aret_21[x][1 - x], Es_21[x], pm_v) for x in range(2)]
                    for cc in fr_c + cb_c:
                        assert cc["status"] in ("primal_dual_certified", "unconstrained"), f"Uncertified 21-pt floor S-lemma: {cc}"
                        assert cc["rel_gap"] < 1e-8
                        reg_21_max_gap = max(reg_21_max_gap, cc["rel_gap"])
                    reg_21_by_p[pm_lbl].append(max(c["ratio"] for c in cb_c) / max(1e-30, max(c["ratio"] for c in fr_c)))
            m1_floor_reg_21pt_r20 = {
                "r": 20.0,
                "n_grid": len(t_dense_21),
                "unrestricted_ratio_median": dense_m1["ratio_pointwise_median"],
                "unrestricted_ratio_q25": dense_m1["ratio_pointwise_q25"],
                "unrestricted_ratio_q75": dense_m1["ratio_pointwise_q75"],
                "p0p001_ratio_median": float(np.median(reg_21_by_p["p0p001"])),
                "p0p001_ratio_q25": float(np.percentile(reg_21_by_p["p0p001"], 25)),
                "p0p001_ratio_q75": float(np.percentile(reg_21_by_p["p0p001"], 75)),
                "p0p01_ratio_median": float(np.median(reg_21_by_p["p0p01"])),
                "p0p01_ratio_q25": float(np.percentile(reg_21_by_p["p0p01"], 25)),
                "p0p01_ratio_q75": float(np.percentile(reg_21_by_p["p0p01"], 75)),
                "max_rel_gap": reg_21_max_gap,
            }
            assert 1.01 < m1_floor_reg_21pt_r20["p0p001_ratio_median"] < 1.03
            assert 0.995 < m1_floor_reg_21pt_r20["p0p01_ratio_median"] < 1.01
        if rv in (5.0, 20.0):
            sf_list, sc_list = [], []
            for tv in m1_short_window_grid:
                U_sw = (evecs_H * np.exp(-1j * float(tv) * evals_H)) @ evecs_H.conj().T
                cr_sw = eval_comb_full(U_sw, rho_bath, dS=4, dE=64, proj_S=[P_ev4, P_od4], bath_ensemble=bath_ens_m1)
                sf_list.append(cr_sw["fresh_delta_F"])
                sc_list.append(cr_sw["comb_delta_F"])
            m1_short_window_summary[f"r_{int(rv)}"] = {
                "n_grid": len(m1_short_window_grid),
                "t_min": float(m1_short_window_grid[0]),
                "t_max": float(m1_short_window_grid[-1]),
                "fresh_dF_avg": float(np.mean(sf_list)),
                "comb_dF_avg": float(np.mean(sc_list)),
                "ratio_of_means": float(np.mean(sc_list)) / max(1e-30, float(np.mean(sf_list))),
            }
        f_avg = float(np.mean(f_list))
        c_avg = float(np.mean(c_list))
        m1_r_scan.append({
            "r": rv,
            "fresh_dF_tavg": f_avg,
            "comb_dF_tavg": c_avg,
            "comb_dB_tavg": float(np.mean(cB_list)),
            "ratio_comb_over_fresh": c_avg / max(1e-30, f_avg),
            "comb_eta_B_worst_tavg": float(np.mean(etaW_list)),
            "comb_eta_B_uniform_tavg": float(np.mean(etaU_list)),
            "fresh_joint_eps_tavg": float(np.mean(fj_list)),
            "comb_joint_eps_tavg": float(np.mean(cj_list)),
            "dense_window_21pt": dense_m1,
        })

    r_m1 = np.array([x["r"] for x in m1_r_scan[2:]])
    f_m1 = np.array([x["fresh_dF_tavg"] for x in m1_r_scan[2:]])
    c_m1 = np.array([x["comb_dF_tavg"] for x in m1_r_scan[2:]])
    slope_m1_fresh = float(np.polyfit(np.log(r_m1), np.log(f_m1), 1)[0])
    slope_m1_comb = float(np.polyfit(np.log(r_m1), np.log(c_m1), 1)[0])
    f_m1_med = np.array([x["dense_window_21pt"]["fresh_dF_median"] for x in m1_r_scan[2:]])
    c_m1_med = np.array([x["dense_window_21pt"]["comb_dF_median"] for x in m1_r_scan[2:]])
    slope_m1_fresh_med = float(np.polyfit(np.log(r_m1), np.log(f_m1_med), 1)[0])
    slope_m1_comb_med = float(np.polyfit(np.log(r_m1), np.log(c_m1_med), 1)[0])
    assert -6.4 < slope_m1_fresh < -5.6
    assert -4.4 < slope_m1_comb < -3.6
    assert -6.4 < slope_m1_fresh_med < -5.6
    assert -4.4 < slope_m1_comb_med < -3.6
    assert m1_r_scan[-1]["ratio_comb_over_fresh"] > 1500.0

    # Time-dependence profile of Model 1 at r = 5.0 (t in [0.2, 12.0]):
    # off-resonant Rabi-like oscillations in fresh_dF vs. coherent quadratic t^2 growth in comb_dF
    M_t5 = g_ym * (5.0 * g3[0] - a2_m1 * g3[1] - a3_m1 * g3[2])
    H_off_t5 = -sum(
        M_t5[a, b] * (psi_dag[a] @ psi[b])
        for a in range(4) for b in range(4) if abs(M_t5[a, b]) > 1e-15
    )
    _, V_o5 = linalg.eigh(herm(H_off_t5[:16, :16]))
    rho_bath_t5 = np.kron(np.eye(4, dtype=np.complex128) / 4.0, np.outer(V_o5[:, 0], V_o5[:, 0].conj()))
    bath_ens_t5 = (np.full(4, 0.25, dtype=np.float64), np.kron(np.eye(4, dtype=np.complex128), V_o5[:, 0:1]))
    H_eff_t5 = herm(H_off_t5 + (1.0 / 25.0) * H_4F_unit)
    ev5, evec5 = linalg.eigh(H_eff_t5)
    t_scan_grid = np.linspace(0.2, 12.0, 30)
    m1_time_scan = []
    for tv in t_scan_grid:
        U_tv = (evec5 * np.exp(-1j * tv * ev5)) @ evec5.conj().T
        cr = eval_comb_full(U_tv, rho_bath_t5, dS=4, dE=64, proj_S=[P_ev4, P_od4], bath_ensemble=bath_ens_t5)
        m1_time_scan.append({
            "t": float(tv),
            "fresh_dF": cr["fresh_delta_F"],
            "comb_dF": cr["comb_delta_F"],
            "comb_dB": cr["comb_delta_B"],
            "fresh_joint_eps": cr["fresh_joint_eps"],
            "comb_joint_eps": cr["comb_joint_eps"],
            "ratio": cr["comb_delta_F"] / max(1e-30, cr["fresh_delta_F"]),
        })
    t_mid = np.array([x["t"] for x in m1_time_scan if 1.0 <= x["t"] <= 6.0])
    c_mid = np.array([x["comb_dF"] for x in m1_time_scan if 1.0 <= x["t"] <= 6.0])
    m1_comb_t_exponent = float(np.polyfit(np.log(t_mid), np.log(c_mid), 1)[0])
    assert 1.5 < m1_comb_t_exponent < 2.2
    assert m1_time_scan[-1]["comb_dF"] > 100.0 * m1_time_scan[0]["comb_dF"]

    res["model1_u2_d3_256D"] = {
        "dim": 256,
        "cl4_even_noncomm_norm": cl4_even_noncomm,
        "gauss_su2_lie_err": gauss_lie_err,
        "u1_gauge_inv_err": u1_gauge_inv_err,
        "dirac_sea_flip_norm": norm_flip_vac,
        "excited_1ph_flip_norm": norm_flip_ph,
        "prop3_1ph_2step_norm_r5": norm_prop3_2step_r5,
        "exact_1ph_gap_r5": exact_1ph_gap_r5,
        "nonreal_background_audit": {
            "kappa_im": kappa_im,
            "pi_asym_norm": pi_nonreal_asym_norm,
            "dirac_sea_flip_norm_nonreal": norm_flip_vac_nonreal,
            "commuting_nonreal_pi_asym_norm": pi_comm_nonreal_asym_norm,
            "physical_D9_BMN_SO6_pi_asym_norm": pi_bmn_phys_asym_norm,
            "physical_D3_j1_fuzzy_Jy_pi_asym_norm": pi_fuzzy_phys_asym_norm,
            "physical_D3_j1_fuzzy_rotated_full_norm": pi_fuzzy_rot_full_norm,
            "physical_D3_j1_fuzzy_spin_partial_norm": pi_fuzzy_spin_partial_norm,
            "physical_D3_j1_fuzzy_rotated_spin_partial_norm": pi_fuzzy_rot_spin_partial_norm,
            "two_color_real_noncomm_full_trans_norm": two_color_full_trans_norm,
            "two_color_real_noncomm_spin_trans_norm": two_color_spin_trans_norm,
            "two_color_real_noncomm_fock_gauss_elem": two_color_fock_gauss_elem,
            "two_color_real_noncomm_fock_gauss_r2_elem": two_color_fock_gauss_elem / 25.0,
            "two_color_real_comm_spin_trans_norm": two_color_comm_spin_trans_norm,
            "two_color_real_comm_fock_gauss_elem": two_color_comm_fock_gauss_elem,
        },
        "prop3_uniform_r_check": m1_prop3_uniform_rows,
        "postselected_excited_bath_audit": m1_postselected_bath_audit,
        "floor_regularized_21pt_r20": m1_floor_reg_21pt_r20,
        "prop1c_memory_bound_check": m1_prop1c_memory_check,
        "op_cross_bilinear_tot_parity_comm_err": op_tot_parity_comm_err,
        "op_cross_bilinear_probe_parity_anti_err": op_probe_parity_anti_err,
        "op_cross_bilinear_even_sector_entry": op_even_sector_entry,
        "slope_fresh": slope_m1_fresh,
        "slope_comb": slope_m1_comb,
        "slope_fresh_dense21_median": slope_m1_fresh_med,
        "slope_comb_dense21_median": slope_m1_comb_med,
        "comb_short_time_t_exponent_r5": m1_comb_t_exponent,
        "short_window_9pt_comparison": m1_short_window_summary,
        "r_scan": m1_r_scan,
        "time_scan_r5": m1_time_scan,
        "floor_protected_rigidity_check": floor_rigidity_m1,
        "floor_protected_rigidity_sweeps": m1_floor_sweeps,
        "floor_regularized_defect_scan": m1_floor_reg_scan,
        "ill_conditioned_endpoint_audit": ill_cond_audit_m1,
    }

    # -------------------------------------------------------------------------
    # MODEL 2: U(2), D=2 Full Dynamical Boson+Fermion (W^2 != 0 + Yukawa + Gauss)
    # -------------------------------------------------------------------------
    g2 = build_gamma_matrices(2)
    majo4 = build_majorana_fock(4)  # 16D fermionic
    dF2 = 16
    th_2 = majo4[0:2]; Th_2 = majo4[2:4]
    psi2 = [(majo4[4 + 2 * a] + 1j * majo4[4 + 2 * a + 1]) / math.sqrt(2.0) for a in range(2)]
    psi2_d = [p.conj().T for p in psi2]
    Psi2 = [[[Th_2[a], psi2[a]], [psi2_d[a], th_2[a]]] for a in range(2)]
    Psi2_comp = []
    for a in range(2):
        comps = []
        for B in range(4):
            op = np.zeros((dF2, dF2), dtype=np.complex128)
            for i in range(2):
                for j in range(2):
                    if abs(T_all[B][j, i]) > 1e-15:
                        op += T_all[B][j, i] * Psi2[a][i][j]
            comps.append(op)
        Psi2_comp.append(comps)
    G_F2 = []
    for A in range(1, 4):
        op = np.zeros((dF2, dF2), dtype=np.complex128)
        for B in range(1, 4):
            for C in range(1, 4):
                comm = T_all[A] @ T_all[B] - T_all[B] @ T_all[A]
                f_val = (-1j * np.trace(comm @ T_all[C])).real
                if abs(f_val) > 1e-15:
                    for a in range(2):
                        op += 0.5j * f_val * (Psi2_comp[a][B] @ Psi2_comp[a][C])
        G_F2.append(herm(op))
    Q_F2 = sum(psi2_d[a] @ psi2[a] for a in range(2)) - np.eye(dF2, dtype=np.complex128)
    G_F2_qm = (G_F2[0] - 1j * G_F2[1]) / math.sqrt(2.0)
    G_F2_12_direct = sum((Th_2[a] - th_2[a]) @ psi2[a] for a in range(2))
    assert float(np.linalg.norm(G_F2_qm - G_F2_12_direct)) < 1e-13
    assert float(np.linalg.norm((Q_F2 @ G_F2_qm - G_F2_qm @ Q_F2) + G_F2_qm)) < 1e-12
    Y_ferm2 = sum(
        g2[1][a, b] * ((th_2[a] - Th_2[a]) @ psi2_d[b])
        for a in range(2) for b in range(2) if abs(g2[1][a, b]) > 1e-15
    )
    th2_s = build_majorana_fock(1)
    Gamma3 = -2j * (th2_s[0] @ th2_s[1])
    P_ev2 = 0.5 * (np.eye(2, dtype=np.complex128) + Gamma3)
    P_od2 = 0.5 * (np.eye(2, dtype=np.complex128) - Gamma3)

    a2_m2 = 0.7
    t_grid_avg = (1.1, 1.7, 2.3)

    def run_m2(
        rv: float,
        Lambda_B: int,
        include_dense: bool = False,
        include_floor_sweep: bool = False,
    ) -> dict[str, Any]:
        states_b, bp, bm, N_tot, Q_B = build_d2_boson_pair_fock(Lambda_B)
        dB = len(states_b)
        omega_B = g_ym * rv
        W_op = (bp + bm.conj().T) / math.sqrt(2.0 * omega_B)
        Pi_W = -1j * math.sqrt(omega_B / 2.0) * (bp - bm.conj().T)
        H_B = omega_B * (N_tot + np.eye(dB, dtype=np.complex128))
        M2 = g_ym * (rv * g2[0] - a2_m2 * g2[1])
        H_F_off = -sum(M2[a, b] * (psi2_d[a] @ psi2[b]) for a in range(2) for b in range(2) if abs(M2[a, b]) > 1e-15)
        L_B = 1j * a2_m2 * Pi_W
        I_F2 = np.eye(dF2, dtype=np.complex128)
        I_B2 = np.eye(dB, dtype=np.complex128)
        L_tot = np.kron(G_F2_qm, I_B2) + np.kron(I_F2, L_B)
        H_yuk = -g_ym * (np.kron(Y_ferm2, W_op) + np.kron(Y_ferm2.conj().T, W_op.conj().T))
        T_coset = (0.5 / (rv ** 2)) * (L_tot.conj().T @ L_tot + L_tot @ L_tot.conj().T)
        H_tot = herm(np.kron(H_F_off, I_B2) + np.kron(I_F2, H_B) + H_yuk + T_coset)
        ev, evec = linalg.eigh(H_tot)
        _, V_o = linalg.eigh(herm(H_F_off[:4, :4]))
        psi_f0 = V_o[:, 0]
        psi_bh0 = np.array([1.0, 0.0], dtype=np.complex128)
        psi_b0 = np.zeros(dB, dtype=np.complex128); psi_b0[0] = 1.0
        # Ordering in np.kron(F, B): S(2) x BH(2) x offF(4) x B(dB) => dE = 8 * dB!
        psi_E0 = np.kron(np.kron(psi_bh0, psi_f0), psi_b0)
        rho_E = np.outer(psi_E0, psi_E0.conj())
        bath_ens_m2 = (np.array([1.0], dtype=np.float64), psi_E0[:, None])
        top_b_idx = [i for i, (n1, n2) in enumerate(states_b) if n1 + n2 == Lambda_B]

        f_list, c_list, cB_list, ew_list, eu_list, fj_list, cj_list, tb_list = [], [], [], [], [], [], [], []
        snap_t17: dict[str, Any] = {}
        floor_sw: list[dict[str, float]] | None = None
        for tv in t_grid_avg:
            U_t = (evec * np.exp(-1j * tv * ev)) @ evec.conj().T
            cr = eval_comb_full(U_t, rho_E, dS=2, dE=8 * dB, proj_S=[P_ev2, P_od2], bath_ensemble=bath_ens_m2)
            assert not cr["bath_rank_unresolved"] and not cr["has_indeterminate_loewner"]
            f_list.append(cr["fresh_delta_F"])
            c_list.append(cr["comb_delta_F"])
            cB_list.append(cr["comb_delta_B"])
            ew_list.append(cr["comb_eta_B_worst"])
            eu_list.append(cr["comb_eta_B_uniform_prior"])
            fj_list.append(cr["fresh_joint_eps"])
            cj_list.append(cr["comb_joint_eps"])
            V1 = U_t @ np.kron(np.eye(2, dtype=np.complex128), psi_E0[:, None])
            V1_4 = V1.reshape(2, 8, dB, 2)
            tb_val = float(np.max(np.sum(np.abs(V1_4[:, :, top_b_idx, :]) ** 2, axis=(0, 1, 2))))
            tb_list.append(tb_val)
            if abs(tv - 1.7) < 1e-12:
                snap_t17 = {
                    "fresh_dF_t17": cr["fresh_delta_F"],
                    "comb_dF_t17": cr["comb_delta_F"],
                    "ratio_t17": cr["comb_delta_F"] / max(1e-30, cr["fresh_delta_F"]),
                    "top_bos_prob_t17": tb_val,
                }
                if include_floor_sweep:
                    U_half_m2 = (evec * np.exp(-1j * (0.5 * tv) * ev)) @ evec.conj().T
                    floor_sw = eval_floor_rigidity_sweep(
                        U_half_m2, rho_E, dS=2, dE=8 * dB, proj_S=[P_ev2, P_od2], bath_ensemble=bath_ens_m2
                    )
        f_avg = float(np.mean(f_list))
        c_avg = float(np.mean(c_list))
        out_m2: dict[str, Any] = {
            "r": rv,
            "Lambda_B": Lambda_B,
            "dim": dF2 * dB,
            "fresh_dF": f_avg,
            "comb_dF": c_avg,
            "comb_dB": float(np.mean(cB_list)),
            "ratio": c_avg / max(1e-30, f_avg),
            "comb_eta_B_worst": float(np.mean(ew_list)),
            "comb_eta_B_uniform": float(np.mean(eu_list)),
            "fresh_joint_eps": float(np.mean(fj_list)),
            "comb_joint_eps": float(np.mean(cj_list)),
            "top_bos_prob": float(np.max(tb_list)),
            **snap_t17,
        }
        if include_dense:
            out_m2["dense_window_21pt"] = summarize_dense_window(
                ev, evec, rho_E, dS=2, dE=8 * dB, proj_S=[P_ev2, P_od2],
                bath_ensemble=bath_ens_m2, check_ep_margin=(Lambda_B == 4),
            )
        if floor_sw is not None:
            out_m2["floor_protected_rigidity_sweep"] = floor_sw
        return out_m2

    def run_m2_time_scan(rv: float, Lambda_B: int) -> list[dict[str, float]]:
        states_b, bp, bm, N_tot, Q_B = build_d2_boson_pair_fock(Lambda_B)
        dB = len(states_b)
        omega_B = g_ym * rv
        W_op = (bp + bm.conj().T) / math.sqrt(2.0 * omega_B)
        Pi_W = -1j * math.sqrt(omega_B / 2.0) * (bp - bm.conj().T)
        H_B = omega_B * (N_tot + np.eye(dB, dtype=np.complex128))
        M2 = g_ym * (rv * g2[0] - a2_m2 * g2[1])
        H_F_off = -sum(M2[a, b] * (psi2_d[a] @ psi2[b]) for a in range(2) for b in range(2) if abs(M2[a, b]) > 1e-15)
        L_B = 1j * a2_m2 * Pi_W
        I_F2 = np.eye(dF2, dtype=np.complex128)
        I_B2 = np.eye(dB, dtype=np.complex128)
        L_tot = np.kron(G_F2_qm, I_B2) + np.kron(I_F2, L_B)
        H_yuk = -g_ym * (np.kron(Y_ferm2, W_op) + np.kron(Y_ferm2.conj().T, W_op.conj().T))
        T_coset = (0.5 / (rv ** 2)) * (L_tot.conj().T @ L_tot + L_tot @ L_tot.conj().T)
        H_tot = herm(np.kron(H_F_off, I_B2) + np.kron(I_F2, H_B) + H_yuk + T_coset)
        ev, evec = linalg.eigh(H_tot)
        _, V_o = linalg.eigh(herm(H_F_off[:4, :4]))
        psi_E0 = np.kron(np.kron(np.array([1.0, 0.0], dtype=np.complex128), V_o[:, 0]),
                         np.eye(dB, dtype=np.complex128)[:, 0])
        rho_E = np.outer(psi_E0, psi_E0.conj())
        bath_ens_m2t = (np.array([1.0], dtype=np.float64), psi_E0[:, None])
        rows_t = []
        for tv in np.linspace(0.2, 6.0, 20):
            U_t = (evec * np.exp(-1j * float(tv) * ev)) @ evec.conj().T
            cr = eval_comb_full(U_t, rho_E, dS=2, dE=8 * dB, proj_S=[P_ev2, P_od2], bath_ensemble=bath_ens_m2t)
            rows_t.append({
                "t": float(tv),
                "fresh_dF": cr["fresh_delta_F"],
                "comb_dF": cr["comb_delta_F"],
                "comb_dB": cr["comb_delta_B"],
                "fresh_joint_eps": cr["fresh_joint_eps"],
                "comb_joint_eps": cr["comb_joint_eps"],
                "ratio": cr["comb_delta_F"] / max(1e-30, cr["fresh_delta_F"]),
            })
        return rows_t

    m2_conv = [run_m2(10.0, lb) for lb in (1, 2, 3, 4)]
    m2_r_scan = [run_m2(rv, 3, include_dense=True) for rv in (3.0, 5.0, 10.0, 20.0)]
    m2_r_scan_lb4 = [run_m2(rv, 4, include_dense=True, include_floor_sweep=True) for rv in (3.0, 5.0, 10.0, 20.0)]
    m2_time_scan_r10 = run_m2_time_scan(10.0, 3)
    assert m2_conv[-1]["top_bos_prob"] < 1e-6
    assert abs(m2_conv[2]["comb_dF"] - m2_conv[3]["comb_dF"]) / m2_conv[3]["comb_dF"] < 1e-3
    assert m2_r_scan[-1]["ratio"] > 2000.0
    assert m2_r_scan_lb4[-1]["ratio"] > 2000.0
    res["model2_u2_d2_bf_coupled"] = {
        "lambda_B_convergence_r10": m2_conv,
        "r_scan_Lambda3": m2_r_scan,
        "r_scan_Lambda4": m2_r_scan_lb4,
        "time_scan_r10_Lambda3": m2_time_scan_r10,
    }

    # -------------------------------------------------------------------------
    # MODEL 3: Full Non-Abelian U(2), D=3 Boson+Fermion (W^2,W^3 != 0 + Exact V_c^tot + Quartic + Yukawa + Exact Q_tot=0 Gauss)
    # -------------------------------------------------------------------------
    Q_F_op = sum(psi_dag[a] @ psi[a] for a in range(4)) - 2.0 * np.eye(dF, dtype=np.complex128)
    qF_diag = np.round(np.diag(Q_F_op).real).astype(int)
    q_offF = qF_diag[:16]
    G_F_qm = (G_F[0] - 1j * G_F[1]) / math.sqrt(2.0)
    G_F_qp = (G_F[0] + 1j * G_F[1]) / math.sqrt(2.0)
    assert float(np.linalg.norm((Q_F_op @ G_F_qm - G_F_qm @ Q_F_op) + G_F_qm)) < 1e-12
    assert float(np.linalg.norm((Q_F_op @ G_F_qp - G_F_qp @ Q_F_op) - G_F_qp)) < 1e-12
    Y_ferm3 = {}
    for a_idx in (1, 2):
        Y_ferm3[a_idx] = sum(
            g3[a_idx][al, be] * ((theta[al] - Theta[al]) @ psi_dag[be])
            for al in range(4) for be in range(4) if abs(g3[a_idx][al, be]) > 1e-15
        )
    a2_m3, a3_m3 = 0.7, 0.5

    def run_m3(
        rv: float,
        Lambda_B: int,
        include_quartic: bool = True,
        yuk_scale: float = 1.0,
        custom_t_grid: list[float] | None = None,
        include_dense: bool = False,
        include_floor_sweep: bool = False,
    ) -> dict[str, Any]:
        states_B, qB_list, bs, N2, N3, Q_B_op = build_d3_boson_fock(Lambda_B)
        dB = len(states_B)
        omega_B = g_ym * math.sqrt(rv ** 2 + a2_m3 ** 2 + a3_m3 ** 2)
        W2 = (bs[0] + bs[1].conj().T) / math.sqrt(2.0 * omega_B)
        W3 = (bs[2] + bs[3].conj().T) / math.sqrt(2.0 * omega_B)
        Pi2 = -1j * math.sqrt(omega_B / 2.0) * (bs[0] - bs[1].conj().T)
        Pi3 = -1j * math.sqrt(omega_B / 2.0) * (bs[2] - bs[3].conj().T)
        H_B_bfg = omega_B * (N2 + N3 + 2.0 * np.eye(dB, dtype=np.complex128))
        L_W = a2_m3 * W2 + a3_m3 * W3
        H_B_sub = herm(-0.5 * (g_ym ** 2) * (L_W.conj().T @ L_W + L_W @ L_W.conj().T))
        assert float(np.linalg.norm(Q_B_op @ H_B_sub - H_B_sub @ Q_B_op)) < 1e-13
        a_vec = np.array([[a2_m3], [a3_m3]], dtype=np.float64)
        K_c_2 = np.eye(2) + (a_vec @ a_vec.T) / (rv ** 2)
        V_c_tot_2 = (omega_B ** 2) * np.eye(2) - (g_ym ** 2) * (a_vec @ a_vec.T)
        kv_eigs_2 = np.sort(np.linalg.eigvals(K_c_2 @ V_c_tot_2).real)
        assert float(np.max(np.abs(np.sqrt(kv_eigs_2) - omega_B))) < 1e-12
        H_B = H_B_bfg + H_B_sub
        C_00 = W2 @ W3.conj().T - W3 @ W2.conj().T
        C_11 = W2.conj().T @ W3 - W3.conj().T @ W2
        H_B_quartic = herm(0.5 * (g_ym ** 2) * (C_00.conj().T @ C_00 + C_11.conj().T @ C_11))
        H_B_full = H_B + H_B_quartic if include_quartic else H_B

        M_mat = g_ym * (rv * g3[0] - a2_m3 * g3[1] - a3_m3 * g3[2])
        H_F_off = -sum(
            M_mat[al, be] * (psi_dag[al] @ psi[be])
            for al in range(4) for be in range(4) if abs(M_mat[al, be]) > 1e-15
        )
        L_B_qm = 1j * (a2_m3 * Pi2 + a3_m3 * Pi3)

        def build_sector(target_Q: int):
            ps = [(io, ib) for io in range(16) for ib in range(dB) if q_offF[io] + qB_list[ib] == target_Q]
            f_arr, b_arr = [], []
            for iS in range(4):
                for iBH in range(4):
                    bf = (iS * 4 + iBH) * 16
                    for (io, ib) in ps:
                        f_arr.append(bf + io)
                        b_arr.append(ib)
            return ps, np.array(f_arr, dtype=int), np.array(b_arr, dtype=int)

        pairs0, idx_F, idx_B = build_sector(0)
        _, idx_Fm1, idx_Bm1 = build_sector(-1)
        _, idx_Fp1, idx_Bp1 = build_sector(+1)
        d_pair = len(pairs0)

        def rk(AF, BB):
            return AF[np.ix_(idx_F, idx_F)] * BB[np.ix_(idx_B, idx_B)]

        def rkr(AF, BB, fr, br, fc, bc):
            return AF[np.ix_(fr, fc)] * BB[np.ix_(br, bc)]

        I_F = np.eye(dF, dtype=np.complex128)
        I_B = np.eye(dB, dtype=np.complex128)
        H_q0 = rk(H_F_off, I_B) + rk(I_F, H_B_full)
        H_yuk = -g_ym * yuk_scale * (
            rk(Y_ferm3[1], W2)
            + rk(Y_ferm3[2], W3)
            + rk(Y_ferm3[1].conj().T, W2.conj().T)
            + rk(Y_ferm3[2].conj().T, W3.conj().T)
        )
        L_0_m1 = rkr(G_F_qm, I_B, idx_Fm1, idx_Bm1, idx_F, idx_B) + rkr(I_F, L_B_qm, idx_Fm1, idx_Bm1, idx_F, idx_B)
        Ld_0_p1 = rkr(G_F_qp, I_B, idx_Fp1, idx_Bp1, idx_F, idx_B) + rkr(I_F, L_B_qm.conj().T, idx_Fp1, idx_Bp1, idx_F, idx_B)
        T_coset = (0.5 / (rv ** 2)) * (L_0_m1.conj().T @ L_0_m1 + Ld_0_p1.conj().T @ Ld_0_p1)
        H_tot = herm(H_q0 + H_yuk + T_coset)
        ev, evec = linalg.eigh(H_tot)

        _, V_off_loc = linalg.eigh(herm(H_F_off[:16, :16]))
        psi_F0 = V_off_loc[:, 0]
        psi_pair0 = np.zeros(d_pair, dtype=np.complex128)
        for p_idx, (io, ib) in enumerate(pairs0):
            if ib == 0:
                psi_pair0[p_idx] = psi_F0[io]
        assert abs(np.linalg.norm(psi_pair0) - 1.0) < 1e-12
        psi_BH0 = np.zeros(4, dtype=np.complex128); psi_BH0[0] = 1.0
        psi_E0 = np.kron(psi_BH0, psi_pair0)
        dE_eff = 4 * d_pair
        rho_E = np.outer(psi_E0, psi_E0.conj())
        bath_ens_m3 = (np.array([1.0], dtype=np.float64), psi_E0[:, None])
        top_mask_pair = np.array([sum(states_B[ib]) == Lambda_B for (_, ib) in pairs0], dtype=bool)
        top_mask_E = np.tile(top_mask_pair, 4)

        if custom_t_grid is not None:
            t_rows = []
            for tv in custom_t_grid:
                U_se = (evec * np.exp(-1j * float(tv) * ev)) @ evec.conj().T
                cr = eval_comb_full(U_se, rho_E, dS=4, dE=dE_eff, proj_S=[P_ev4, P_od4], bath_ensemble=bath_ens_m3)
                t_rows.append({
                    "t": float(tv),
                    "fresh_dF": cr["fresh_delta_F"],
                    "comb_dF": cr["comb_delta_F"],
                    "comb_dB": cr["comb_delta_B"],
                    "fresh_joint_eps": cr["fresh_joint_eps"],
                    "comb_joint_eps": cr["comb_joint_eps"],
                    "ratio": cr["comb_delta_F"] / max(1e-30, cr["fresh_delta_F"]),
                })
            return {"r": rv, "Lambda_B": Lambda_B, "dim_q0": 16 * d_pair, "time_scan": t_rows}

        f_list, c_list, cB_list, ew_list, eu_list, fj_list, cj_list, tb_list = [], [], [], [], [], [], [], []
        snap_t17: dict[str, Any] = {}
        floor_sw_m3: list[dict[str, float]] | None = None
        for tv in t_grid_avg:
            U_se = (evec * np.exp(-1j * tv * ev)) @ evec.conj().T
            cr = eval_comb_full(U_se, rho_E, dS=4, dE=dE_eff, proj_S=[P_ev4, P_od4], bath_ensemble=bath_ens_m3)
            assert not cr["bath_rank_unresolved"] and not cr["has_indeterminate_loewner"]
            f_list.append(cr["fresh_delta_F"])
            c_list.append(cr["comb_delta_F"])
            cB_list.append(cr["comb_delta_B"])
            ew_list.append(cr["comb_eta_B_worst"])
            eu_list.append(cr["comb_eta_B_uniform_prior"])
            fj_list.append(cr["fresh_joint_eps"])
            cj_list.append(cr["comb_joint_eps"])
            V1 = U_se @ np.kron(np.eye(4, dtype=np.complex128), psi_E0[:, None])
            V1_3 = V1.reshape(4, dE_eff, 4)
            tb_val = float(np.max(np.sum(np.abs(V1_3[:, top_mask_E, :]) ** 2, axis=(0, 1))))
            tb_list.append(tb_val)
            if abs(tv - 1.7) < 1e-12:
                snap_t17 = {
                    "fresh_dF_t17": cr["fresh_delta_F"],
                    "comb_dF_t17": cr["comb_delta_F"],
                    "ratio_t17": cr["comb_delta_F"] / max(1e-30, cr["fresh_delta_F"]),
                    "top_bos_prob_t17": tb_val,
                }
                if include_floor_sweep:
                    U_half_m3 = (evec * np.exp(-1j * (0.5 * tv) * ev)) @ evec.conj().T
                    floor_sw_m3 = eval_floor_rigidity_sweep(
                        U_half_m3, rho_E, dS=4, dE=dE_eff, proj_S=[P_ev4, P_od4], bath_ensemble=bath_ens_m3
                    )
        f_avg = float(np.mean(f_list))
        c_avg = float(np.mean(c_list))
        out_m3: dict[str, Any] = {
            "r": rv,
            "Lambda_B": Lambda_B,
            "dim_q0": 16 * d_pair,
            "include_quartic": include_quartic,
            "yuk_scale": yuk_scale,
            "fresh_dF": f_avg,
            "comb_dF": c_avg,
            "comb_dB": float(np.mean(cB_list)),
            "ratio": c_avg / max(1e-30, f_avg),
            "comb_eta_B_worst": float(np.mean(ew_list)),
            "comb_eta_B_uniform": float(np.mean(eu_list)),
            "fresh_joint_eps": float(np.mean(fj_list)),
            "comb_joint_eps": float(np.mean(cj_list)),
            "top_bos_prob": float(np.max(tb_list)),
            **snap_t17,
        }
        if include_dense:
            out_m3["dense_window_21pt"] = summarize_dense_window(
                ev, evec, rho_E, dS=4, dE=dE_eff, proj_S=[P_ev4, P_od4],
                bath_ensemble=bath_ens_m3, check_ep_margin=(Lambda_B == 2),
            )
        if rv == 3.0 and Lambda_B == 2 and include_dense and include_quartic and yuk_scale == 1.0:
            # Long-time pure-EP boundary check (Ref 1 §6.3): at r=3, t=100, spec(E0) > 1/2
            # so P_0^{(1/2)} = I_4 != P_0 and pure-EP normalized trace distance on I_4/4 is nonzero (~0.0462).
            U_t100 = (evec * np.exp(-1j * 100.0 * ev)) @ evec.conj().T
            embed_100 = np.kron(np.eye(4, dtype=np.complex128), psi_E0[:, None])
            V1_100 = (U_t100 @ embed_100).reshape(4, dE_eff, 4)
            W0_100 = np.einsum("ij,jeb->ieb", P_ev4, V1_100).reshape(4 * dE_eff, 4)
            W1_100 = np.einsum("ij,jeb->ieb", P_od4, V1_100).reshape(4 * dE_eff, 4)
            E0_100 = herm(W0_100.conj().T @ W0_100)
            w_e0_100 = [float(x) for x in linalg.eigvalsh(E0_100)]
            assert w_e0_100[0] > 0.5
            P_ind_100 = spectral_indicator(E0_100, 0.5)
            assert float(np.linalg.norm(P_ind_100 - np.eye(4, dtype=np.complex128))) < 1e-13
            rho_in_100 = np.eye(4, dtype=np.complex128) / 4.0
            # Pure-EP post-measurement states for rho = I_4/4
            sig0_100 = herm(np.einsum("iea,ab,jeb->ij", W0_100.reshape(4, dE_eff, 4), rho_in_100, W0_100.reshape(4, dE_eff, 4).conj()))
            sig1_100 = herm(np.einsum("iea,ab,jeb->ij", W1_100.reshape(4, dE_eff, 4), rho_in_100, W1_100.reshape(4, dE_eff, 4).conj()))
            phi_100 = herm(sig0_100 + sig1_100)
            comp0_100 = herm(P_ind_100 @ phi_100 @ P_ind_100)
            ep_dist_t100 = trace_norm(sig0_100 / float(np.trace(sig0_100).real) - comp0_100 / float(np.trace(comp0_100).real))
            assert ep_dist_t100 > 0.04
            out_m3["ep_long_time_t100_boundary"] = {
                "t": 100.0,
                "spec_E0": w_e0_100,
                "P_ind_equals_I4": True,
                "ep_trace_dist_max_mixed": float(ep_dist_t100),
            }
        if floor_sw_m3 is not None:
            out_m3["floor_protected_rigidity_sweep"] = floor_sw_m3
        return out_m3

    m3_lb1 = [run_m3(rv, 1) for rv in (3.0, 5.0, 10.0, 20.0)]
    m3_lb2 = [run_m3(rv, 2, include_dense=True, include_floor_sweep=True) for rv in (3.0, 5.0, 10.0, 20.0)]
    m3_lb3 = [run_m3(rv, 3, include_dense=True) for rv in (3.0, 10.0, 20.0)]
    m3_no_quartic_r3 = run_m3(3.0, 2, include_quartic=False, yuk_scale=1.0)
    m3_no_quartic_r3_lb3 = run_m3(3.0, 3, include_quartic=False, yuk_scale=1.0)
    m3_no_yukawa_r10 = run_m3(10.0, 2, include_quartic=True, yuk_scale=0.0)
    m3_time_scan_r10 = run_m3(10.0, 2, custom_t_grid=[float(x) for x in np.linspace(0.2, 6.0, 20)])

    r_m3 = np.array([x["r"] for x in m3_lb2[1:]])
    f_m3 = np.array([x["fresh_dF"] for x in m3_lb2[1:]])
    c_m3 = np.array([x["comb_dF"] for x in m3_lb2[1:]])
    slope_m3_fresh = float(np.polyfit(np.log(r_m3), np.log(f_m3), 1)[0])
    slope_m3_comb = float(np.polyfit(np.log(r_m3), np.log(c_m3), 1)[0])
    assert m3_lb2[-1]["ratio"] > 2000.0
    assert m3_lb3[-1]["ratio"] > 2000.0
    assert m3_lb2[-1]["top_bos_prob"] < 1e-4
    assert m3_lb3[-1]["top_bos_prob"] < 1e-5
    assert abs(m3_lb3[0]["fresh_dF"] - m3_no_quartic_r3_lb3["fresh_dF"]) > 1e-4
    assert m3_no_yukawa_r10["comb_dF"] < 0.02 * m3_lb2[2]["comb_dF"]
    assert m3_lb2[2]["comb_eta_B_worst"] > 0.25

    # Aggregate pure-EP spectral block separation check across all 315 window pairs (Models 1-3, 21 pts each)
    ep_315_margins = (
        [x["dense_window_21pt"]["ep_min_margin"] for x in m1_r_scan]
        + [x["dense_window_21pt"]["ep_min_margin"] for x in m2_r_scan_lb4]
        + [x["dense_window_21pt"]["ep_min_margin"] for x in m3_lb2]
    )
    assert len(ep_315_margins) == 15  # 15 x 21 = 315 (model, r, t) pairs
    ep_315_min_margin = float(min(ep_315_margins))
    assert ep_315_min_margin > 0.40

    res["model3_u2_d3_full_nonabelian_bf"] = {
        "r_scan_Lambda1": m3_lb1,
        "r_scan_Lambda2": m3_lb2,
        "r_scan_Lambda3": m3_lb3,
        "slope_fresh_Lambda2": slope_m3_fresh,
        "slope_comb_Lambda2": slope_m3_comb,
        "ep_window_315pair_min_margin": ep_315_min_margin,
        "control_no_quartic_r3": m3_no_quartic_r3,
        "control_no_quartic_r3_Lambda3": m3_no_quartic_r3_lb3,
        "control_no_yukawa_r10": m3_no_yukawa_r10,
        "time_scan_r10_Lambda2": m3_time_scan_r10["time_scan"],
    }

    # -------------------------------------------------------------------------
    # MODEL 4: 512D U(3), D=2 Multi-Color Non-Abelian SYM (N_BH = 2, R_BH = 0 vs 1.0)
    # -------------------------------------------------------------------------
    majo9 = build_majorana_fock(9)  # 18 Majoranas on 512D
    d512 = 512
    th_u3 = [majo9[0], majo9[1]]
    Th_u3 = []
    for a in range(2):
        base = 2 + 4 * a
        t00 = majo9[base]; t11 = majo9[base + 1]
        t01 = (majo9[base + 2] + 1j * majo9[base + 3]) / math.sqrt(2.0)
        Th_u3.append([[t00, t01], [t01.conj().T, t11]])
    psi_u3, psid_u3 = [], []
    for a in range(2):
        pa, pda = [], []
        for i in range(2):
            base = 10 + 4 * a + 2 * i
            op = (majo9[base] + 1j * majo9[base + 1]) / math.sqrt(2.0)
            pa.append(op); pda.append(op.conj().T)
        psi_u3.append(pa); psid_u3.append(pda)
    Psi_u3 = []
    for a in range(2):
        mat = [[None] * 3 for _ in range(3)]
        for i in range(2):
            for j in range(2):
                mat[i][j] = Th_u3[a][i][j]
            mat[i][2] = psi_u3[a][i]
            mat[2][i] = psid_u3[a][i]
        mat[2][2] = th_u3[a]
        Psi_u3.append(mat)

    T_su3 = gell_mann_orthonormal()
    Psi_u3_comp = []
    for a in range(2):
        comps = []
        for A in range(8):
            op = np.zeros((d512, d512), dtype=np.complex128)
            for i in range(3):
                for j in range(3):
                    if abs(T_su3[A][j, i]) > 1e-15:
                        op += T_su3[A][j, i] * Psi_u3[a][i][j]
            comps.append(op)
        Psi_u3_comp.append(comps)
    f_su3 = np.zeros((8, 8, 8), dtype=np.float64)
    for A in range(8):
        for B in range(8):
            comm = T_su3[A] @ T_su3[B] - T_su3[B] @ T_su3[A]
            for C in range(8):
                f_su3[A, B, C] = (-1j * np.trace(comm @ T_su3[C])).real
    G_F3 = []
    for A in range(8):
        op = np.zeros((d512, d512), dtype=np.complex128)
        for B in range(8):
            for C in range(8):
                if abs(f_su3[A, B, C]) > 1e-14:
                    for a in range(2):
                        op += 0.5j * f_su3[A, B, C] * (Psi_u3_comp[a][B] @ Psi_u3_comp[a][C])
        G_F3.append(herm(op))
    # Coset generators of U(3) / (U(2) x U(1)) are indices 3, 4, 5, 6 (Gell-Mann 4, 5, 6, 7)!
    H_coset_u3_unit = herm(0.5 * sum(G_F3[A] @ G_F3[A] for A in (3, 4, 5, 6)))
    # Verify exact commutation of probe parity Gamma3_full with BH-subalgebra U(2) generators A in {0,1,2,7}
    Gamma3_512 = np.kron(Gamma3, np.eye(256, dtype=np.complex128))
    u2_sub_inv_err = max(float(np.linalg.norm(Gamma3_512 @ G_F3[A] - G_F3[A] @ Gamma3_512)) for A in (0, 1, 2, 7))
    assert u2_sub_inv_err < 1e-12

    m4_results = {}
    m4_results_neutral = {}
    m4_neutral_meta = {}
    m4_time_scan_r5_ext = []
    for R_u3_lbl, R_u3, res_gens in [
        ("point_R0", 0.0, (0, 1, 2, 7)),
        ("extended_R1", 1.0, (2, 7)),
    ]:
        # Build bath-sector residual gauge Casimir C_E = sum_{A in res_gens} (G_A^E)^2
        # Verify each residual generator factorizes as I_2 x G_A^E
        C_E256 = np.zeros((256, 256), dtype=np.complex128)
        for A in res_gens:
            GA_E = herm(G_F3[A][:256, :256])
            assert float(np.linalg.norm(G_F3[A] - np.kron(np.eye(2, dtype=np.complex128), GA_E))) < 1e-13
            C_E256 += GA_E @ GA_E
        C_E256 = herm(C_E256)
        wC_e, VC_e = linalg.eigh(C_E256)
        ker_mask_e = wC_e < 1e-9
        assert float(np.min(wC_e[~ker_mask_e])) > 0.1
        V_ker_e = VC_e[:, ker_mask_e]
        P_res_e = herm(V_ker_e @ V_ker_e.conj().T)
        ker_dim_e = int(np.sum(ker_mask_e))

        rows_u3 = []
        rows_u3_neut = []
        A2_u3 = np.diag([R_u3, -R_u3]).astype(np.complex128)
        unproj_weight_r5 = None
        for rv in [1.0, 1.5, 3.0, 5.0, 10.0]:
            H_off_u3 = np.zeros((d512, d512), dtype=np.complex128)
            for a in range(2):
                for b in range(2):
                    for i in range(2):
                        for j in range(2):
                            coeff = -g_ym * (rv * g2[0][a, b] * (1.0 if i == j else 0.0) - g2[1][a, b] * A2_u3[i, j])
                            if abs(coeff) > 1e-15:
                                H_off_u3 += coeff * (psid_u3[a][i] @ psi_u3[b][j])
            _, V_o16 = linalg.eigh(herm(H_off_u3[:16, :16]))
            psi_v16 = V_o16[:, 0]
            rho_E256 = np.kron(np.eye(16, dtype=np.complex128) / 16.0, np.outer(psi_v16, psi_v16.conj()))
            bath_ens_u3 = (
                np.full(16, 1.0 / 16.0, dtype=np.float64),
                np.kron(np.eye(16, dtype=np.complex128), psi_v16[:, None]),
            )
            w_neut = float(np.trace(P_res_e @ rho_E256).real)
            assert w_neut > 0.1
            rho_E256_neut = herm((P_res_e @ rho_E256 @ P_res_e) / w_neut)
            assert abs(float(np.trace(P_res_e @ rho_E256_neut).real) - 1.0) < 1e-13
            rank_neut_u3 = 4 if R_u3_lbl == "point_R0" else 8
            w_rn, V_rn = linalg.eigh(rho_E256_neut)
            assert abs(float(w_rn[-rank_neut_u3]) - 1.0 / rank_neut_u3) < 1e-12
            assert abs(float(w_rn[-(rank_neut_u3 + 1)])) < 1e-13
            bath_ens_u3_neut = (w_rn[-rank_neut_u3:].astype(np.float64), V_rn[:, -rank_neut_u3:])
            if rv == 5.0:
                unproj_weight_r5 = w_neut
            H_tot_u3 = herm(H_off_u3 + (1.0 / (rv ** 2)) * H_coset_u3_unit)
            for A in res_gens:
                assert float(np.linalg.norm(H_tot_u3 @ G_F3[A] - G_F3[A] @ H_tot_u3)) < 1e-12
            ev_u3, evec_u3 = linalg.eigh(H_tot_u3)
            f_u3, c_u3, cB_u3, ew_u3, eu_u3, fj_u3, cj_u3 = [], [], [], [], [], [], []
            fn_u3, cn_u3, cBn_u3, ewn_u3, fjn_u3, cjn_u3 = [], [], [], [], [], []
            for tv in [1.1, 1.7, 2.3]:
                U_u3 = (evec_u3 * np.exp(-1j * tv * ev_u3)) @ evec_u3.conj().T
                cr = eval_comb_full(U_u3, rho_E256, dS=2, dE=256, proj_S=[P_ev2, P_od2], bath_ensemble=bath_ens_u3)
                assert not cr["bath_rank_unresolved"] and not cr["has_indeterminate_loewner"]
                f_u3.append(cr["fresh_delta_F"])
                c_u3.append(cr["comb_delta_F"])
                cB_u3.append(cr["comb_delta_B"])
                ew_u3.append(cr["comb_eta_B_worst"])
                eu_u3.append(cr["comb_eta_B_uniform_prior"])
                fj_u3.append(cr["fresh_joint_eps"])
                cj_u3.append(cr["comb_joint_eps"])
                cr_n = eval_comb_full(U_u3, rho_E256_neut, dS=2, dE=256, proj_S=[P_ev2, P_od2], bath_ensemble=bath_ens_u3_neut)
                assert not cr_n["bath_rank_unresolved"] and not cr_n["has_indeterminate_loewner"]
                fn_u3.append(cr_n["fresh_delta_F"])
                cn_u3.append(cr_n["comb_delta_F"])
                cBn_u3.append(cr_n["comb_delta_B"])
                ewn_u3.append(cr_n["comb_eta_B_worst"])
                fjn_u3.append(cr_n["fresh_joint_eps"])
                cjn_u3.append(cr_n["comb_joint_eps"])
            if R_u3_lbl == "extended_R1" and rv == 5.0:
                for tv in np.linspace(0.2, 6.0, 20):
                    U_u3 = (evec_u3 * np.exp(-1j * float(tv) * ev_u3)) @ evec_u3.conj().T
                    cr = eval_comb_full(U_u3, rho_E256_neut, dS=2, dE=256, proj_S=[P_ev2, P_od2], bath_ensemble=bath_ens_u3_neut)
                    m4_time_scan_r5_ext.append({
                        "t": float(tv),
                        "fresh_dF": cr["fresh_delta_F"],
                        "comb_dF": cr["comb_delta_F"],
                        "comb_dB": cr["comb_delta_B"],
                        "fresh_joint_eps": cr["fresh_joint_eps"],
                        "comb_joint_eps": cr["comb_joint_eps"],
                        "ratio": cr["comb_delta_F"] / max(1e-30, cr["fresh_delta_F"]),
                    })
            dense_u3 = summarize_dense_window(
                ev_u3, evec_u3, rho_E256, dS=2, dE=256, proj_S=[P_ev2, P_od2], bath_ensemble=bath_ens_u3
            )
            dense_u3_neut = summarize_dense_window(
                ev_u3, evec_u3, rho_E256_neut, dS=2, dE=256, proj_S=[P_ev2, P_od2], bath_ensemble=bath_ens_u3_neut
            )
            f_avg = float(np.mean(f_u3))
            c_avg = float(np.mean(c_u3))
            rows_u3.append({
                "r": rv,
                "fresh_dF": f_avg,
                "comb_dF": c_avg,
                "comb_dB": float(np.mean(cB_u3)),
                "ratio": c_avg / max(1e-30, f_avg),
                "comb_eta_B_worst": float(np.mean(ew_u3)),
                "comb_eta_B_uniform": float(np.mean(eu_u3)),
                "fresh_joint_eps": float(np.mean(fj_u3)),
                "comb_joint_eps": float(np.mean(cj_u3)),
                "dense_window_21pt": dense_u3,
            })
            fn_avg = float(np.mean(fn_u3))
            cn_avg = float(np.mean(cn_u3))
            rows_u3_neut.append({
                "r": rv,
                "fresh_dF": fn_avg,
                "comb_dF": cn_avg,
                "comb_dB": float(np.mean(cBn_u3)),
                "ratio": cn_avg / max(1e-30, fn_avg),
                "comb_eta_B_worst": float(np.mean(ewn_u3)),
                "fresh_joint_eps": float(np.mean(fjn_u3)),
                "comb_joint_eps": float(np.mean(cjn_u3)),
                "dense_window_21pt": dense_u3_neut,
            })
        assert all(row["comb_eta_B_worst"] >= 0.49 for row in rows_u3)
        assert all(row["comb_eta_B_worst"] >= 0.35 for row in rows_u3_neut)
        assert rows_u3_neut[-1]["comb_eta_B_worst"] >= 0.49
        m4_results[R_u3_lbl] = rows_u3
        m4_results_neutral[R_u3_lbl] = rows_u3_neut
        m4_neutral_meta[R_u3_lbl] = {
            "residual_generator_indices": list(res_gens),
            "singlet_kernel_dim": ker_dim_e,
            "unprojected_singlet_weight_r5": float(unproj_weight_r5),
        }
    for idx_r in (1, 2, 3, 4):
        assert m4_results["extended_R1"][idx_r]["ratio"] > 2.0 * m4_results["point_R0"][idx_r]["ratio"]
        assert m4_results_neutral["extended_R1"][idx_r]["ratio"] > 2.0 * m4_results_neutral["point_R0"][idx_r]["ratio"]

    res["model4_u3_d2_512D"] = {
        "dim": 512,
        "u2_subalgebra_gauge_inv_err": u2_sub_inv_err,
        "residual_gauge_neutral_meta": m4_neutral_meta,
        "scans_gauge_neutral": m4_results_neutral,
        "scans": m4_results,
        "time_scan_r5_extended": m4_time_scan_r5_ext,
    }

    # -------------------------------------------------------------------------
    # CONTROL BENCHMARK: Generic Weak-Coupling 1-Qubit + 4-Level Bath (No SYM Selection Rule)
    # Separates generic Theorem 4(b) full-rank kinematics (eta_B_worst ~ O(0.5-0.8), comb_dB ~ O(1-2))
    # from the Dirac-sea real-symmetry first-order suppression specific to SYM Model 1.
    # -------------------------------------------------------------------------
    rng_ctrl = np.random.default_rng(SEED + 606)
    H_B_ctrl = herm(rng_ctrl.normal(size=(4, 4)) + 1j * rng_ctrl.normal(size=(4, 4)))
    H_B_ctrl /= float(np.max(np.abs(linalg.eigvalsh(H_B_ctrl))))
    H_int_ctrl = herm(rng_ctrl.normal(size=(8, 8)) + 1j * rng_ctrl.normal(size=(8, 8)))
    H_int_ctrl /= float(np.max(np.abs(linalg.eigvalsh(H_int_ctrl))))
    _, V_B_ctrl = linalg.eigh(H_B_ctrl)
    rho_E_ctrl = np.outer(V_B_ctrl[:, 0], V_B_ctrl[:, 0].conj())
    ens_E_ctrl = (np.array([1.0], dtype=np.float64), V_B_ctrl[:, :1])
    P0_q = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    P1_q = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    H0_ctrl = np.kron(np.eye(2, dtype=np.complex128), H_B_ctrl)

    ctrl_eps_rows = []
    ctrl_time_scan = []
    for eps_c in [0.3, 0.1, 0.03, 0.01]:
        H_c = herm(H0_ctrl + eps_c * H_int_ctrl)
        ev_c, evec_c = linalg.eigh(H_c)
        f_l, c_l, cB_l, ew_l, eu_l, fj_l, cj_l = [], [], [], [], [], [], []
        for tv in [1.1, 1.7, 2.3]:
            U_c = (evec_c * np.exp(-1j * tv * ev_c)) @ evec_c.conj().T
            cr = eval_comb_full(U_c, rho_E_ctrl, dS=2, dE=4, proj_S=[P0_q, P1_q], bath_ensemble=ens_E_ctrl)
            f_l.append(cr["fresh_delta_F"])
            c_l.append(cr["comb_delta_F"])
            cB_l.append(cr["comb_delta_B"])
            ew_l.append(cr["comb_eta_B_worst"])
            eu_l.append(cr["comb_eta_B_uniform_prior"])
            fj_l.append(cr["fresh_joint_eps"])
            cj_l.append(cr["comb_joint_eps"])
        if abs(eps_c - 0.03) < 1e-12:
            for tv in np.linspace(0.2, 6.0, 20):
                U_c = (evec_c * np.exp(-1j * float(tv) * ev_c)) @ evec_c.conj().T
                cr = eval_comb_full(U_c, rho_E_ctrl, dS=2, dE=4, proj_S=[P0_q, P1_q], bath_ensemble=ens_E_ctrl)
                ctrl_time_scan.append({
                    "t": float(tv),
                    "fresh_dF": cr["fresh_delta_F"],
                    "comb_dF": cr["comb_delta_F"],
                    "comb_dB": cr["comb_delta_B"],
                    "ratio": cr["comb_delta_F"] / max(1e-30, cr["fresh_delta_F"]),
                })
        f_avg = float(np.mean(f_l))
        c_avg = float(np.mean(c_l))
        ctrl_eps_rows.append({
            "eps": eps_c,
            "fresh_dF": f_avg,
            "comb_dF": c_avg,
            "comb_dB": float(np.mean(cB_l)),
            "ratio": c_avg / max(1e-30, f_avg),
            "comb_eta_B_worst": float(np.mean(ew_l)),
            "comb_eta_B_uniform": float(np.mean(eu_l)),
            "fresh_joint_eps": float(np.mean(fj_l)),
            "comb_joint_eps": float(np.mean(cj_l)),
        })
    # Confirm generic kinematic signature at weak coupling eps=0.01:
    # worst-case eta_B stays O(1) and comb_dB stays O(1) WITHOUT symmetry protection,
    # whereas comb/fresh ratio stays bounded O(1) (no growing eps^{-2} separation).
    assert ctrl_eps_rows[-1]["comb_eta_B_worst"] > 0.45
    assert ctrl_eps_rows[-1]["comb_dB"] > 0.8
    assert ctrl_eps_rows[-1]["ratio"] < 15.0
    res["generic_weak_coupling_control"] = {
        "dS": 2,
        "dE": 4,
        "eps_scan": ctrl_eps_rows,
        "time_scan_eps0p03": ctrl_time_scan,
    }

    # -------------------------------------------------------------------------
    # SELECTION-RULE-MATCHED vs. GENERIC RANDOM CONTROL (M9 / Proposition 3 Audit)
    # 20 independent seeds, 1-qubit + 4-level bath, fixed coupling eps = 0.05,
    # bath gap Delta in {1, 2, 4, 8, 16, 32}, comparing:
    #   (A) Generic: H = I x (Delta H_B0) + eps * sigma_x x B   (<g|B|g> != 0)
    #   (B) Selection-rule-matched: B_sr = B - <g|B|g> |g><g|   (<g|B_sr|g> = 0, <n|B_sr|n> != 0)
    # on BOTH legacy 3-pt {1.1, 1.7, 2.3} and pre-specified dense 41-pt [0.5, 2.5] grids.
    # Confirms Proposition 3: parametric ratio growth ~ Delta^2 t^2 is a general first-order
    # selection-rule + growing-gap mechanism (NOT unique to SYM), while generic controls stay O(1).
    # -------------------------------------------------------------------------
    sx_q = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    I2_q = np.eye(2, dtype=np.complex128)
    eps_sr = 0.05
    deltas_sr = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0]
    t_dense_41 = [float(x) for x in np.linspace(0.5, 2.5, 41)]
    t_3pt = [1.1, 1.7, 2.3]
    n_seeds_sr = 20

    def run_sr_ensemble(zero_ground_diag: bool) -> dict[str, Any]:
        by_delta: list[dict[str, Any]] = []
        # Pre-generate 20 fixed seeds (identical bath/coupling draws across generic vs. matched!)
        draws = []
        for s_idx in range(n_seeds_sr):
            rng_s = np.random.default_rng(SEED + 700 + s_idx)
            # Random 4-level bath spectrum normalized with E_0 = 0 and excited gap in [1, 2]
            raw_H = herm(rng_s.normal(size=(4, 4)) + 1j * rng_s.normal(size=(4, 4)))
            wB_raw, VB = linalg.eigh(raw_H)
            # Normalize excited energies to [1.0, 2.0] so gap is cleanly Delta
            e_exc = 1.0 + (wB_raw[1:] - wB_raw[1]) / max(1e-9, (wB_raw[-1] - wB_raw[1]))
            H_B0 = np.diag([0.0, float(e_exc[0]), float(e_exc[1]), float(e_exc[2])]).astype(np.complex128)
            B_raw = herm(rng_s.normal(size=(4, 4)) + 1j * rng_s.normal(size=(4, 4)))
            # Rotate into bath eigenbasis and ensure non-trivial <g|B|g> for generic control
            B_op = herm(VB.conj().T @ B_raw @ VB)
            if zero_ground_diag:
                B_op[0, 0] = 0.0
            else:
                if abs(B_op[0, 0]) < 0.25:
                    B_op[0, 0] = 0.5
            B_op /= float(np.max(np.abs(linalg.eigvalsh(B_op))))
            draws.append((H_B0, B_op))
        rho_g4 = np.zeros((4, 4), dtype=np.complex128); rho_g4[0, 0] = 1.0
        for dlt in deltas_sr:
            seed_med_fresh_41, seed_med_comb_41, seed_med_rat_41 = [], [], []
            seed_rat_of_med_41, seed_rat_3pt = [], []
            for (H_B0, B_op) in draws:
                H_tot = herm(np.kron(I2_q, dlt * H_B0) + eps_sr * np.kron(sx_q, B_op))
                ev_s, evec_s = linalg.eigh(H_tot)
                f41, c41, r41 = [], [], []
                for tv in t_dense_41:
                    U_s = (evec_s * np.exp(-1j * tv * ev_s)) @ evec_s.conj().T
                    cr = eval_comb_full(U_s, rho_g4, dS=2, dE=4, proj_S=[P0_q, P1_q])
                    f41.append(cr["fresh_delta_F"])
                    c41.append(cr["comb_delta_F"])
                    r41.append(cr["comb_delta_F"] / max(1e-30, cr["fresh_delta_F"]))
                f3, c3 = [], []
                for tv in t_3pt:
                    U_s = (evec_s * np.exp(-1j * tv * ev_s)) @ evec_s.conj().T
                    cr = eval_comb_full(U_s, rho_g4, dS=2, dE=4, proj_S=[P0_q, P1_q])
                    f3.append(cr["fresh_delta_F"])
                    c3.append(cr["comb_delta_F"])
                fm = float(np.median(f41))
                cm = float(np.median(c41))
                seed_med_fresh_41.append(fm)
                seed_med_comb_41.append(cm)
                seed_med_rat_41.append(float(np.median(r41)))
                seed_rat_of_med_41.append(cm / max(1e-30, fm))
                seed_rat_3pt.append(float(np.mean(c3)) / max(1e-30, float(np.mean(f3))))
            by_delta.append({
                "Delta": dlt,
                "fresh_dF_median_41pt": float(np.median(seed_med_fresh_41)),
                "comb_dF_median_41pt": float(np.median(seed_med_comb_41)),
                "ratio_pointwise_median_41pt": float(np.median(seed_med_rat_41)),
                "ratio_pointwise_q10_41pt": float(np.percentile(seed_med_rat_41, 10)),
                "ratio_pointwise_q90_41pt": float(np.percentile(seed_med_rat_41, 90)),
                "ratio_of_medians_41pt": float(np.median(seed_rat_of_med_41)),
                "ratio_3pt_median_over_seeds": float(np.median(seed_rat_3pt)),
            })
        d_arr = np.array([row["Delta"] for row in by_delta[1:]], dtype=np.float64)
        f_arr = np.array([row["fresh_dF_median_41pt"] for row in by_delta[1:]], dtype=np.float64)
        c_arr = np.array([row["comb_dF_median_41pt"] for row in by_delta[1:]], dtype=np.float64)
        r_arr = np.array([row["ratio_pointwise_median_41pt"] for row in by_delta[1:]], dtype=np.float64)
        d_tail = np.array([row["Delta"] for row in by_delta[3:]], dtype=np.float64)
        r_tail = np.array([row["ratio_pointwise_median_41pt"] for row in by_delta[3:]], dtype=np.float64)
        return {
            "n_seeds": n_seeds_sr,
            "eps": eps_sr,
            "by_delta": by_delta,
            "slope_fresh_vs_Delta": float(np.polyfit(np.log(d_arr), np.log(f_arr), 1)[0]),
            "slope_comb_vs_Delta": float(np.polyfit(np.log(d_arr), np.log(c_arr), 1)[0]),
            "slope_ratio_vs_Delta": float(np.polyfit(np.log(d_arr), np.log(r_arr), 1)[0]),
            "slope_ratio_asymptotic_tail": float(np.polyfit(np.log(d_tail), np.log(r_tail), 1)[0]),
        }

    sr_generic = run_sr_ensemble(zero_ground_diag=False)
    sr_matched = run_sr_ensemble(zero_ground_diag=True)
    assert abs(sr_generic["slope_ratio_vs_Delta"]) < 0.25
    assert sr_generic["by_delta"][-1]["ratio_pointwise_median_41pt"] < 5.0
    assert 1.40 < sr_matched["slope_ratio_vs_Delta"] < 2.20
    assert 1.65 < sr_matched["slope_ratio_asymptotic_tail"] < 2.25
    assert sr_matched["by_delta"][-1]["ratio_pointwise_median_41pt"] > 300.0

    # Common-norm sensitivity check on the exact same 20 raw draws (verifies individual
    # operator-norm normalization vs. common raw-matrix normalization agrees to < 0.1%)
    common_norm_tail_meds = []
    for dlt in (8.0, 16.0, 32.0):
        s_rats = []
        for s_idx in range(n_seeds_sr):
            rng_s = np.random.default_rng(SEED + 700 + s_idx)
            raw_H = herm(rng_s.normal(size=(4, 4)) + 1j * rng_s.normal(size=(4, 4)))
            wB_raw, VB = linalg.eigh(raw_H)
            e_exc = 1.0 + (wB_raw[1:] - wB_raw[1]) / max(1e-9, (wB_raw[-1] - wB_raw[1]))
            H_B0 = np.diag([0.0, float(e_exc[0]), float(e_exc[1]), float(e_exc[2])]).astype(np.complex128)
            B_raw = herm(rng_s.normal(size=(4, 4)) + 1j * rng_s.normal(size=(4, 4)))
            B_gen = herm(VB.conj().T @ B_raw @ VB)
            if abs(B_gen[0, 0]) < 0.25:
                B_gen[0, 0] = 0.5
            common_scale = float(np.max(np.abs(linalg.eigvalsh(B_gen))))
            B_sr_common = B_gen.copy()
            B_sr_common[0, 0] = 0.0
            B_sr_common /= common_scale
            H_tot = herm(np.kron(I2_q, dlt * H_B0) + eps_sr * np.kron(sx_q, B_sr_common))
            ev_s, evec_s = linalg.eigh(H_tot)
            rho_g4_c = np.zeros((4, 4), dtype=np.complex128); rho_g4_c[0, 0] = 1.0
            r41 = []
            for tv in t_dense_41:
                U_s = (evec_s * np.exp(-1j * tv * ev_s)) @ evec_s.conj().T
                cr = eval_comb_full(U_s, rho_g4_c, dS=2, dE=4, proj_S=[P0_q, P1_q])
                r41.append(cr["comb_delta_F"] / max(1e-30, cr["fresh_delta_F"]))
            s_rats.append(float(np.median(r41)))
        common_norm_tail_meds.append(float(np.median(s_rats)))
    common_norm_tail_slope = float(np.polyfit(np.log([8.0, 16.0, 32.0]), np.log(common_norm_tail_meds), 1)[0])
    assert abs(common_norm_tail_meds[-1] - sr_matched["by_delta"][-1]["ratio_pointwise_median_41pt"]) / sr_matched["by_delta"][-1]["ratio_pointwise_median_41pt"] < 0.01

    # 6D degenerate-eigenspace counterexample verifying why Proposition 3 hypothesis (ii)
    # MUST be formulated via the basis-invariant eigenspace projector Q_nu rather than individual vectors:
    # H = I_2 x Delta(|a><a| + |b><b|) + eps X x (|a><g| + |g><a| + |b><b|)
    H_B_deg = np.diag([0.0, 1.0, 1.0]).astype(np.complex128)
    B_deg = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], dtype=np.complex128)
    V_deg = np.kron(sx_q, B_deg)
    Q_g_deg = np.diag([1.0, 0.0, 0.0]).astype(np.complex128)
    Q_exc_deg = np.diag([0.0, 1.0, 1.0]).astype(np.complex128)
    P0_6 = np.kron(P0_q, np.eye(3, dtype=np.complex128))
    P1_6 = np.kron(P1_q, np.eye(3, dtype=np.complex128))
    # Per-eigenvector |n> = (|a> + |b>)/sqrt(2) gives nonzero P0 V_nn P1 V_ng P0 = P0 / (2 sqrt(2)),
    # yet the basis-invariant eigenspace product (P0 x Q_exc) V (P1 x Q_exc) V (P0 x Q_g) vanishes identically!
    n_vec_deg = np.array([0.0, 1.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    g_vec_deg = np.array([1.0, 0.0, 0.0], dtype=np.complex128)
    V_nn_deg = (n_vec_deg.conj() @ B_deg @ n_vec_deg) * sx_q
    V_ng_deg = (n_vec_deg.conj() @ B_deg @ g_vec_deg) * sx_q
    per_vec_norm_deg = float(np.linalg.norm(P0_q @ V_nn_deg @ P1_q @ V_ng_deg @ P0_q, ord=2))
    eigspace_prod_norm_deg = float(np.linalg.norm(
        (P0_6 @ np.kron(I2_q, Q_exc_deg)) @ V_deg @ (P1_6 @ np.kron(I2_q, Q_exc_deg)) @ V_deg @ (P0_6 @ np.kron(I2_q, Q_g_deg)),
        ord=2,
    ))
    assert abs(per_vec_norm_deg - 1.0 / (2.0 * math.sqrt(2.0))) < 1e-13
    assert eigspace_prod_norm_deg < 1e-14
    rho_g3_deg = np.diag([1.0, 0.0, 0.0]).astype(np.complex128)
    deg_ce_rows = []
    for mult_pi in (9, 31, 101):
        dlt_d = float(mult_pi) * math.pi
        H_d6 = herm(dlt_d * np.kron(I2_q, H_B_deg) + 0.05 * V_deg)
        U_d6 = linalg.expm(-1j * 1.0 * H_d6)
        cr_d6 = eval_comb_full(U_d6, rho_g3_deg, dS=2, dE=3, proj_S=[P0_q, P1_q])
        rat_d6 = cr_d6["comb_delta_F"] / cr_d6["fresh_delta_F"]
        assert abs(rat_d6 - 1.0) < 1e-10
        deg_ce_rows.append({
            "Delta_over_pi": mult_pi,
            "fresh_dF": cr_d6["fresh_delta_F"],
            "comb_dF": cr_d6["comb_delta_F"],
            "ratio": rat_d6,
        })

    # Uniformity counterexamples demonstrating why Proposition 3 requires a UNIFORM positive
    # lower bound m_* > 0 on the bath-weighted transition norm (pointwise nonvanishing is insufficient):
    # (1) 4D vanishing-coupling family (Ref 2 §3): H_B = diag(0, Delta), V = X x B_eta with eta = Delta^{-2},
    #     ||V||_op = 1, eps = Delta^{-1}, t = 1 -> comb/fresh -> 1 as Delta -> inf despite pointwise nonzero (ii).
    rho_g2_unif = np.diag([1.0, 0.0]).astype(np.complex128)
    unif_4d_rows = []
    for mult_pi in (9, 31, 101, 301):
        dlt_u = float(mult_pi) * math.pi
        eta_u = 1.0 / (dlt_u ** 2)
        eps_u = 1.0 / dlt_u
        s_u = math.sqrt(1.0 - eta_u)
        B_u = np.array([[0.0, s_u], [s_u, eta_u]], dtype=np.complex128)
        assert abs(float(np.linalg.norm(B_u, ord=2)) - 1.0) < 1e-13
        H_u4 = herm(np.kron(I2_q, np.diag([0.0, dlt_u]).astype(np.complex128)) + eps_u * np.kron(sx_q, B_u))
        U_u4 = linalg.expm(-1j * 1.0 * H_u4)
        cr_u4 = eval_comb_full(U_u4, rho_g2_unif, dS=2, dE=2, proj_S=[P0_q, P1_q])
        rat_u4 = cr_u4["comb_delta_F"] / cr_u4["fresh_delta_F"]
        unif_4d_rows.append({
            "Delta_over_pi": mult_pi,
            "eta": eta_u,
            "transition_amp": eta_u * s_u,
            "ratio": rat_u4,
            "Delta_sq": dlt_u ** 2,
        })
    assert unif_4d_rows[-1]["ratio"] < 1.001 and unif_4d_rows[-1]["ratio"] < unif_4d_rows[0]["ratio"]

    # (2) 6D non-degenerate rotating-eigenbasis family (Ref 1 §3):
    #     H_B = Delta |a_th><a_th| + 2 Delta |b_th><b_th|, fixed V = X x (|a><g|+|g><a|+|b><b|),
    #     fixed rho_E = |g><g|, eps = Delta^{-1}, t = 1:
    #     rotating theta = Delta^{-3/2} gives pointwise nonzero cos(th)*sin^2(th) > 0 yet ratio -> 1,
    #     contrasted against fixed theta = 0.45 where ratio grows O(Delta^2).
    unif_6d_rows = []
    for mult_pi in (9, 31, 101):
        dlt_u = float(mult_pi) * math.pi
        eps_u = 1.0 / dlt_u
        th_rot = dlt_u ** (-1.5)
        pair_r = {}
        for lbl_th, th_u in (("rotating", th_rot), ("fixed_0p45", 0.45)):
            c_th, s_th = math.cos(th_u), math.sin(th_u)
            a_th = np.array([0.0, c_th, s_th], dtype=np.complex128)
            b_th = np.array([0.0, -s_th, c_th], dtype=np.complex128)
            HB_th = dlt_u * (np.outer(a_th, a_th.conj()) + 2.0 * np.outer(b_th, b_th.conj()))
            H_u6 = herm(np.kron(I2_q, HB_th) + eps_u * V_deg)
            U_u6 = linalg.expm(-1j * 1.0 * H_u6)
            cr_u6 = eval_comb_full(U_u6, rho_g3_deg, dS=2, dE=3, proj_S=[P0_q, P1_q])
            pair_r[lbl_th] = cr_u6["comb_delta_F"] / cr_u6["fresh_delta_F"]
        unif_6d_rows.append({
            "Delta_over_pi": mult_pi,
            "theta_rot": th_rot,
            "transition_norm_rot": math.cos(th_rot) * (math.sin(th_rot) ** 2),
            "ratio_rotating": pair_r["rotating"],
            "ratio_fixed_0p45": pair_r["fixed_0p45"],
        })
    assert unif_6d_rows[-1]["ratio_rotating"] < 1.0001
    assert unif_6d_rows[-1]["ratio_fixed_0p45"] > 1000.0

    res["selection_rule_matched_random_control"] = {
        "dS": 2,
        "dE": 4,
        "n_seeds": n_seeds_sr,
        "eps": eps_sr,
        "t_dense_41pt_window": [0.5, 2.5],
        "generic_nonzero_gBg": sr_generic,
        "selection_rule_matched_zero_gBg": sr_matched,
        "common_norm_sensitivity": {
            "Delta_grid": [8.0, 16.0, 32.0],
            "matched_ratio_medians_41pt": common_norm_tail_meds,
            "matched_tail_slope": common_norm_tail_slope,
        },
        "prop3_degenerate_subspace_counterexample": {
            "per_eigenvector_norm": per_vec_norm_deg,
            "basis_invariant_eigenspace_norm": eigspace_prod_norm_deg,
            "rows": deg_ce_rows,
        },
        "prop3_uniformity_counterexamples": {
            "vanishing_coupling_4d": unif_4d_rows,
            "rotating_nondegenerate_6d": unif_6d_rows,
        },
    }
    res["s6_loewner_call_audit"] = _stop_loewner_tracker()
    return res


# =============================================================================
# Publication-Grade Vector PDF Figure Generation (4 Figures)
# =============================================================================

def generate_figures(data: dict[str, Any]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 9.8,
        "axes.labelsize": 9.0,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "lines.linewidth": 1.7,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
        "pdf.fonttype": 42,
    })

    # Okabe-Ito colorblind-safe palette
    C_BLUE = "#0072B2"
    C_ORANGE = "#D55E00"
    C_GREEN = "#009E73"
    C_PURPLE = "#CC79A7"
    C_YELLOW = "#E69F00"
    C_SKY = "#56B4E9"
    C_DARK = "#222222"

    # -------------------------------------------------------------------------
    # FIGURE 1: Ward-EOM, BMN Gap Dichotomy, Sylvester Tachyon, Virial-Ward
    # -------------------------------------------------------------------------
    s1 = data["S1_ward_bmn_tachyon"]
    fig, axs = plt.subplots(2, 2, figsize=(10.4, 7.6), constrained_layout=True)

    # (a) BFSS off-shell O(1/r^3) anomaly vs BMN 1/2-BPS on-shell restoration
    ax = axs[0, 0]
    bfss = s1["bfss_vs_bmn_scan"]["bfss_offshell_scan"]
    bmn = s1["bfss_vs_bmn_scan"]["bmn_onshell_scan"]
    sad = s1["bfss_vs_bmn_scan"]["bmn_unstable_saddle_r5"]
    ctrl = s1["bfss_vs_bmn_scan"]["commuting_yet_anomalous_control"]
    rs = [x["r"] for x in bfss]
    d_bfss = [abs(x["delta_kv_minus_bfg"]) for x in bfss]
    d_bmn = [max(1e-15, abs(x["delta_kv_minus_bfg"])) for x in bmn]
    ax.loglog(rs, d_bfss, "o-", color=C_ORANGE, label=f"BFSS off-shell (slope {s1['bfss_vs_bmn_scan']['bfss_offshell_r_slope']:.2f})")
    ax.loglog(rs, d_bmn, "s--", color=C_GREEN, label=r"BMN $\frac{1}{2}$-BPS on-shell ($E_{\mathrm{EOM}}=0$)")
    ax.scatter([sad["r"]], [max(1e-15, abs(sad["delta_kv_minus_bfg"]))], marker="^", s=58, color=C_BLUE, zorder=7,
               label=r"BMN unstable saddle ($A^i=\frac{\mu}{6g}J^i$)")
    ax.scatter([ctrl["r"]], [abs(ctrl["delta_kv_minus_bfg"])], marker="D", s=52, color=C_PURPLE, zorder=6,
               label=r"Commuting off-shell ($[K_c,V_c]=0$)")
    r_ref = np.array([5.0, 35.0])
    ax.loglog(r_ref, d_bfss[1] * (r_ref / rs[1]) ** (-3.0) * 0.72, ":", color=C_DARK, lw=1.2, label=r"Reference $r^{-3}$")
    ax.set_xlabel(r"Radial separation $r$")
    ax.set_ylabel(r"$|E_0(K_c V_c) - E_0(V_c^{\mathrm{BFG}})|$")
    ax.set_title(r"(a) Off-Shell $O(r^{-3})$ Discrepancy vs. BMN Restoration")
    ax.set_ylim(1e-16, 2.0)
    ax.legend(loc="center left", frameon=True, framealpha=0.92, fontsize=7.2)

    # (b) BMN Fermion Gap Dichotomy: SO(6) protected vs SO(3) zero-mode crossing
    ax = axs[0, 1]
    gap = s1["bmn_fermion_gap_dichotomy"]["scan"]
    r_g = [x["r"] for x in gap]
    ax.plot(r_g, [x["gap_so6_point"] for x in gap], "-", color=C_BLUE, label=r"$SO(6)$ axis, point cluster ($\geq gr$)")
    ax.plot(r_g, [x["gap_so6_fuzzy_j1"] for x in gap], "--", color=C_SKY, label=r"$SO(6)$ axis, $j=1$ fuzzy sphere")
    ax.plot(r_g, [x["gap_so3_point"] for x in gap], "-", color=C_ORANGE, label=r"$SO(3)$ axis, point cluster (zero at $\mu/4g$)")
    ax.plot(r_g, [x["gap_so3_fuzzy_j1"] for x in gap], "-.", color=C_PURPLE, label=r"$SO(3)$ axis, $j=1$ sphere (shifted zero)")
    rc = s1["bmn_fermion_gap_dichotomy"]["r_cross"]
    ax.axvline(rc, color=C_DARK, ls=":", lw=1.1)
    ax.annotate(r"$r = \mu/(4g) = 0.75$", xy=(rc, 0.02), xytext=(rc + 0.42, 0.14),
                arrowprops=dict(arrowstyle="->", lw=0.9, color=C_DARK), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.90, edgecolor="#CCCCCC"))
    ax.set_xlabel(r"Radial separation $r$")
    ax.set_ylabel(r"Minimum fermion gap $\min |M_F^{\mathrm{BMN}}|$")
    ax.set_title(r"(b) BMN Fermion-Gap $SO(6)$ vs. $SO(3)$ Dichotomy")
    ax.set_ylim(-0.08, 2.8)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # (c) Sylvester bosonic tachyonic instability threshold r_tach
    ax = axs[1, 0]
    tach = s1["sylvester_tachyon"]
    for key, lbl, col, ls in [
        ("D3_flux_j1", r"$D=3$ flux, $j=1$", C_GREEN, "-"),
        ("D5_pauli_jhalf", r"$D=5$ Pauli $S^2$, $j=1/2$", C_BLUE, "--"),
        ("D9_flux_j3half", r"$D=9$ flux, $j=3/2$", C_ORANGE, "-."),
        ("D9_flux_j2", r"$D=9$ flux, $j=2$", C_PURPLE, ":"),
    ]:
        rec = tach[key]
        ax.plot(rec["r_profile"], rec["min_eig_kv_profile"], ls=ls, color=col,
                label=f"{lbl} ($r_{{\\mathrm{{tach}}}}={rec['r_tach_kv']:.2f}$)")
    ax.axhline(0.0, color=C_DARK, lw=1.1)
    ax.axhspan(-3.2, 0.0, color="#FFCCCC", alpha=0.22)
    ax.text(0.36, -2.6, "Tachyonic region (Sylvester invariant)", fontsize=7.8, color="#8B0000")
    ax.set_xlabel(r"Radial separation $r$")
    ax.set_ylabel(r"$\lambda_{\min}(K_c^{1/2} V_c^{\mathrm{tot}} K_c^{1/2})$")
    ax.set_title(r"(c) Sylvester-Invariant Bosonic Tachyonic Threshold")
    ax.set_ylim(-3.2, 5.2)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # (d) D=3 4th-order Yoshida Virial-Ward trajectory
    ax = axs[1, 1]
    vw = s1["virial_ward_yoshida"]
    ax.plot(vw["sample_t"], vw["sample_avg_2T"], "-", color=C_BLUE, label=r"Running $\langle 2 T_{\mathrm{bg}} \rangle_T$")
    ax.plot(vw["sample_t"], vw["sample_avg_AE"], "--", color=C_ORANGE, label=r"Running $\langle \mathrm{Tr}(A^a E_a^{\mathrm{YM}}) \rangle_T$")
    ax.set_xlabel(r"Integration time $T$ (4th-order Yoshida, $\Delta t = 5\times 10^{-4}$)")
    ax.set_ylabel(r"Time-averaged Virial–Ward trace")
    ax.set_title(r"(d) $D=3$ Symplectic Virial–Ward Convergence")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax.text(
        0.64, 0.95,
        f"Max $|\\Delta E|$ = {vw['max_energy_err']:.1e}\n"
        f"Final rel. diff = {100*vw['relative_diff_2T_vs_AE']:.2f}%",
        transform=ax.transAxes, fontsize=7.8, va="top",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.92, edgecolor="#CCCCCC"),
    )

    fig.savefig(FIG_DIR / "fig1_ward_bmn_tachyon.pdf", format="pdf", bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 2: Fermionic Dirac-Sea Tilt, 't Hooft Window & Real-Time Infall
    # -------------------------------------------------------------------------
    s2 = data["S2_fermionic_tilt_infall"]
    fig, axs = plt.subplots(2, 2, figsize=(10.4, 7.6), constrained_layout=True)

    # (a) N_BH scaling of r_{1/2}^{(F)} vs r_{1/2}^{(B)}
    ax = axs[0, 0]
    rows = s2["scaling_and_thooft_window"]["rows"]
    Ns = [r["N_BH"] for r in rows]
    rFs = [r["r_half_F"] for r in rows]
    rBs = [r["r_half_B"] for r in rows]
    ax.loglog(Ns, rFs, "o-", color=C_BLUE, label=f"Fermionic $r_{{1/2}}^{{(F)}}$ (slope {s2['scaling_and_thooft_window']['fitted_exp_rF']:.3f})")
    ax.loglog(Ns, rBs, "s--", color=C_ORANGE, label=f"Bosonic $r_{{1/2}}^{{(B)}}$ (slope {s2['scaling_and_thooft_window']['fitted_exp_rB']:.3f})")
    row_512 = [r for r in rows if r["N_BH"] == 512][0]
    ax.annotate(f"{row_512['ratio_F_over_B']:.2f}x at $N_{{\\mathrm{{BH}}}}=512$",
                xy=(512, row_512["r_half_F"]), xytext=(75, row_512["r_half_B"] * 2.1),
                arrowprops=dict(arrowstyle="->", lw=0.9, color=C_DARK), fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.90, edgecolor="#CCCCCC"))
    ax.set_xlabel(r"Background cluster rank $N_{\mathrm{BH}}$")
    ax.set_ylabel(r"Half-overlap radius $r_{1/2} / R_{\mathrm{BH}}$")
    ax.set_title(r"(a) Fermionic $N_{\mathrm{BH}}^{1/2}$ vs. Bosonic $N_{\mathrm{BH}}^{1/4}$ Scaling")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # (b) Canonical 't Hooft strong-coupling validity window (Itzhaki et al. 1998)
    ax = axs[0, 1]
    lF_fix = [r["lambda_eff_F_fixedR"] for r in rows]
    lB_fix = [r["lambda_eff_B_fixedR"] for r in rows]
    lF_hor = [r["lambda_eff_F_horizon"] for r in rows]
    ax.loglog(Ns, lB_fix, "s--", color=C_ORANGE, label=r"Bosonic $\lambda_{\mathrm{eff}}(r_{1/2}^{(B)})$ (fixed $R$, $\propto N^{+1/4}$)")
    ax.loglog(Ns, lF_fix, "o-", color=C_BLUE, label=r"Fermionic $\lambda_{\mathrm{eff}}(r_{1/2}^{(F)})$ (fixed $R$, $\propto N^{-1/2}$)")
    ax.loglog(Ns, lF_hor, "^-.", color=C_GREEN, label=r"Fermionic $\lambda_{\mathrm{eff}}(r_{1/2}^{(F)})$ ($R=r_{\mathrm{strong}}$, $\propto N^{-3/2}$)")
    ax.axhline(1.0, color=C_DARK, ls=":", lw=1.2)
    ax.axhspan(1.0, 200.0, color="#FFCCCC", alpha=0.20)
    ax.text(2.4, 24.0, r"Strong coupling ($\lambda_{\mathrm{eff}} > 1$)", fontsize=7.8, color="#8B0000")
    ax.text(25.0, 0.22, r"Perturbative ($\lambda_{\mathrm{eff}} \ll 1$)", fontsize=7.8, color="#005533")
    ax.set_xlabel(r"Background cluster rank $N_{\mathrm{BH}}$")
    ax.set_ylabel(r"Effective 't Hooft coupling $\lambda_{\mathrm{eff}} = N_{\mathrm{BH}} / (g r^3)$")
    ax.set_title(r"(b) Canonical 't Hooft Coupling Window ($g=1$, $U=gr$)")
    ax.set_ylim(1e-7, 160.0)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.3)

    # (c) Single-mode exterior dominance: 1 < Z < Z_*^{(R)} = 130.98 and 1 < Z < Z_*^{(C)} = 17.94
    ax = axs[1, 0]
    fund = s2["dirac_tilt_fundamentals"]
    Z_c = fund["Z_curve"]
    Z_star = fund["single_mode_crossover_Z_star"]
    Z_star_c = fund["complex_mode_crossover_Z_star"]
    ax.semilogx(Z_c, fund["fermion_single_mode_curve"], "-", color=C_BLUE, label=r"Fermionic $p_F^{(1)} = (1 + Z^{-1/2})/2$")
    ax.semilogx(Z_c, fund["boson_single_mode_curve"], "--", color=C_ORANGE, label=r"Bosonic real $p_B^{(1,\mathbb{R})} = 2 Z^{1/4}/(1 + Z^{1/2})$")
    ax.semilogx(Z_c, fund["boson_complex_mode_curve"], "-.", color=C_PURPLE, label=r"Bosonic complex $p_B^{(1,\mathbb{C})} = (p_B^{(1,\mathbb{R})})^2$")
    ax.axvline(Z_star, color=C_DARK, ls=":", lw=1.1)
    ax.axvline(Z_star_c, color=C_PURPLE, ls=":", lw=1.0)
    ax.axvspan(1.0, Z_star, color="#CCE5FF", alpha=0.20, label=r"Lean-proved domain $1 < Z < Z_*^{(\mathbb{R})}$")
    ax.annotate(f"$Z_*^{{(\\mathbb{{R}})}} \\approx {Z_star:.1f}$", xy=(Z_star, 0.545), xytext=(Z_star * 0.45, 0.72),
                arrowprops=dict(arrowstyle="->", lw=0.9, color=C_DARK), fontsize=7.8,
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", alpha=0.90, edgecolor="none"))
    ax.set_xlabel(r"Geometric ratio $Z = 1 + R_{\mathrm{BH}}^2 / r^2$")
    ax.set_ylabel("Single-mode squared overlap")
    ax.set_title(r"(c) Exterior Fermionic Dominance ($1 < Z < Z_*$)")
    ax.set_ylim(0.30, 1.04)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.0)

    # (d) Real-time zero-point-cancelled N_BH=2, D=2 radial infall (bare vs dressed dictionaries)
    ax = axs[1, 1]
    sim = s2["realtime_susy_infall"]["main_N301_KB4"]
    st = s2["realtime_susy_infall"]["static_v0_control"]
    ax.plot(sim["t_vals"], sim["Vu_susy"], "o-", ms=3.4, color=C_BLUE,
            label=f"Bare SUSY $V_u^{{\\mathrm{{bare\\text{{-}}SUSY}}}}$ ({sim['final_Vu_susy']:.4f})")
    ax.plot(sim["t_vals"], sim["Vu_bos_squeezed_dict"], "^-.", ms=3.2, color=C_PURPLE,
            label=f"Boson-only dressed ({sim['final_Vu_bos_squeezed_dict']:.4f})")
    ax.plot(sim["t_vals"], sim["Vu_bos_only"], "s--", ms=3.2, color=C_ORANGE,
            label=f"Bare bosonic $V_u^{{\\mathrm{{bare\\text{{-}}bos}}}}$ ({sim['final_Vu_bos_only']:.4f})")
    ax.plot(sim["t_vals"], sim["Vu_dressed_susy"], "d-", ms=3.2, color=C_GREEN,
            label=f"Full SUSY dressed ({sim['final_Vu_dressed_susy']:.4f})")
    ax.plot(sim["t_vals"], st["Vu_susy_traj"], ":", color=C_DARK, lw=1.4,
            label=r"Static control ($v_0=0$)")
    ax.annotate(f"{sim['final_ratio_susy_to_bos']:.1f}x bare ratio;\n{sim['final_suppression_dressed_vs_bare']:.1f}x dressed drop",
                xy=(sim["t_vals"][-1], sim["final_Vu_susy"]),
                xytext=(0.14, 0.0205),
                arrowprops=dict(arrowstyle="->", lw=0.9, color=C_DARK), fontsize=7.6,
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.92, edgecolor="#CCCCCC"))
    ax.set_xlabel(r"Evolution time $t$ ($r_0=9.5 \to 5.9$, $E_{0,0}(r)\equiv 0$)")
    ax.set_ylabel(r"Vacuum infidelity $V_u(t)$")
    ax.set_title(r"(d) Real-Time $N_{\mathrm{BH}}=2, D=2$ Zero-Force Infall")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.9)

    fig.savefig(FIG_DIR / "fig2_fermion_tilt_susy_infall.pdf", format="pdf", bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 3: Forward Flooding vs Bidirectional Rigidity, Universal d=M Collapse & Comb Reset
    # -------------------------------------------------------------------------
    s3 = data["S3_forward_rcpl"]
    s4 = data["S4_bidirectional_rigidity"]
    s5 = data["S5_process_tensor_comb"]
    fig, axs = plt.subplots(2, 2, figsize=(10.4, 7.6), constrained_layout=True)

    # (a) C^3 forward-only flooding vs bidirectional 2*sqrt(2) saturation (EXACT delta_F on x-axis!)
    ax = axs[0, 0]
    fl = s3["c3_flooding_counterexample"]
    sat = s4["c3_saturation_and_uniformity"]["theta_saturation"]
    ax.semilogx([x["delta_F"] for x in fl], [x["norm_trace_dist"] for x in fl], "o-", color=C_ORANGE,
                label=r"Forward-only $\mathbb{C}^3$ flooding: $4/(2+\varepsilon) \to 2$")
    ax.semilogx([x["delta_F"] for x in sat], [x["norm_trace_dist"] for x in sat], "s-", color=C_BLUE,
                label=r"Bidirectional $\mathbb{C}^3$ witness: $2\sqrt{2\delta_F}$ (exact)")
    ax.semilogx([x["delta_F"] for x in sat], [x["full_rigidity_bound"] for x in sat], "--", color=C_GREEN,
                label=r"Theorem 2(a) upper bound ($\tau=1/2$)")
    ax.set_xlabel(r"Forward relative-CPL parameter $\delta_F$")
    ax.set_ylabel(r"Normalized trace distance $\|\hat\sigma_x - \hat\varphi_x\|_1$")
    ax.set_title(r"(a) Forward Flooding No-Go vs. Bidirectional Saturation")
    ax.set_ylim(-0.05, 2.25)
    ax.legend(loc="center left", frameon=True, framealpha=0.92)

    # (b) Exact d <= M Additive Obstruction (delta_F + delta_B >= 1) vs d = M + 1 continuous family
    ax = axs[0, 1]
    sc = s4["universal_d_eq_M_collapse"]["scatter_points"]
    fams = s4["universal_d_eq_M_collapse"]["d_eq_M_plus_1_continuous_families"]
    sat_dM = s4["universal_d_eq_M_collapse"]["exact_d_eq_M_saturation_family"]["d3_M3"]
    for key, lbl, col, mk in [
        ("M3", r"Non-PVM $d=M=3$ trials", C_ORANGE, "o"),
        ("M4", r"Non-PVM $d=M=4$ trials", C_PURPLE, "^"),
        ("M5", r"Non-PVM $d=M=5$ trials", C_YELLOW, "v"),
    ]:
        pts = np.array(sc[key])
        if len(pts) > 0:
            ax.scatter(pts[:, 0], pts[:, 1], s=14, alpha=0.50, color=col, marker=mk, label=lbl)
    # Lower bound line: delta_F + delta_B = 1 (tight for all d = M >= 2, Theorem 2(c))
    dF_lin = np.linspace(0.0, 1.0, 100)
    ax.plot(dF_lin, 1.0 - dF_lin, "-", color=C_DARK, lw=2.0, label=r"Lower bound $\delta_F + \delta_B = 1$ (tight at $d=M$)")
    ax.fill_between(dF_lin, 0.0, 1.0 - dF_lin, color="#FFCCCC", alpha=0.16)
    ax.scatter([x["delta_F"] for x in sat_dM], [x["delta_B"] for x in sat_dM],
               marker="*", s=62, color=C_BLUE, zorder=7, label=r"Analytic $d=M$ saturation ($\lambda, 1-\lambda$)")
    # Contrast with explicit continuous d = M + 1 family (M=3 -> d=4) approaching (0,0)
    fam3 = fams["d4_M3"]
    ax.plot([x["delta_F"] for x in fam3], [x["delta_B"] for x in fam3], "D-", ms=4.5, color=C_GREEN,
            label=r"Continuous $d=M+1$ ($d=4,M=3$) $\to (0,0)$")
    ax.set_xlabel(r"Forward relative error $\delta_F$")
    ax.set_ylabel(r"Backward relative error $\delta_B$")
    ax.set_title(r"(b) Additive $d \leq M$ Obstruction ($\delta_F+\delta_B\geq 1$) vs. $d=M+1$")
    ax.set_xlim(-0.02, 1.05)
    ax.set_ylim(-0.04, 1.35)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.7)

    # (c) Rare-branch uniformity & optimal-tau tradeoff
    ax = axs[1, 0]
    rare = s4["c3_saturation_and_uniformity"]["rare_branch_uniformity"]
    ax.semilogx([x["p0"] for x in rare], [x["norm_trace_dist"] for x in rare], "o-", color=C_BLUE,
                label=r"Actual $\|\hat\sigma_0 - \hat\varphi_0\|_1$ ($\theta=0.1$)")
    ax.semilogx([x["p0"] for x in rare], [x["uniform_bound"] for x in rare], "--", color=C_GREEN,
                label=r"Uniform bound (independent of $p_0$)")
    ax.invert_xaxis()
    ax.set_xlabel(r"Rare-branch probability $p_0 \to 10^{-6}$ (log scale)")
    ax.set_ylabel(r"Normalized trace distance $\|\hat\sigma_0 - \hat\varphi_0\|_1$")
    ax.set_title(r"(c) Rare-Branch Uniformity ($p_0 \in [10^{-6}, 0.5]$)")
    ax.set_ylim(0.0, 0.34)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)
    # Inset showing tau tradeoff cleanly below y=0.17 (zero overlap with y=0.20 curve!)
    tt = s4["c3_saturation_and_uniformity"]["tau_tradeoff"]
    ins = ax.inset_axes([0.12, 0.10, 0.44, 0.40])
    ins.plot(tt["tau_grid"], tt["bound_curve"], "-", color=C_PURPLE, lw=1.4)
    ins.axvline(tt["tau_opt"], color=C_DARK, ls=":", lw=0.9)
    ins.text(0.14, 0.80, r"$\tau$-tradeoff ($\tau_{\mathrm{opt}}=" + f"{tt['tau_opt']:.3f}$)",
             transform=ins.transAxes, fontsize=6.8, bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.85, edgecolor="#DDDDDD"))
    ins.tick_params(labelsize=6.5)
    ins.set_ylim(0.05, 0.30)

    # (d) Symmetric forward & backward Markov comb recovery over bath reset p_reset in [0,1] on U_dep
    ax = axs[1, 1]
    id_dep = s5["markov_reset_interpolation"]["U_dep"]
    ps = [x["p_reset"] for x in id_dep]
    ax.plot(ps, [x["delta_F_comb_p"] for x in id_dep], "o-", ms=3.5, color=C_BLUE, label=r"Comb $\delta_F^{(p)} = \delta_B^{(p)}$")
    ax.plot(ps, [x["mu_rel_F"] for x in id_dep], "s--", ms=3.5, color=C_ORANGE, label=r"Non-Markovianity $\mu_{\mathrm{rel}}^{(F,B)}(p)$")
    ax.plot(ps, [x["sum_F_bound"] for x in id_dep], "-.", color=C_GREEN, lw=2.0, label=r"Sum $\delta^{(p)} + \mu_{\mathrm{rel}}(p) \equiv \delta^{\mathrm{fresh}} = 1/2$")
    ax.set_xlabel(r"Bath-reset probability $p_{\mathrm{reset}}$ ($U_{\mathrm{dep}}$)")
    ax.set_ylabel("Relative error / non-Markovianity norm")
    ax.set_title(r"(d) Symmetric Forward & Backward Markov Recovery")
    ax.set_ylim(-0.04, 0.78)
    ax.legend(loc="upper center", frameon=True, framealpha=0.92)

    fig.savefig(FIG_DIR / "fig3_bidirectional_rcpl_comb.pdf", format="pdf", bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)

    # -------------------------------------------------------------------------
    # FIGURE 4: Fixed-Background SYM Benchmarks, Selection-Rule Control & Floor Bridge
    # -------------------------------------------------------------------------
    s6 = data["S6_autonomous_sym_comb"]
    fig, axs = plt.subplots(2, 2, figsize=(10.4, 7.6), constrained_layout=True)

    # (a) Models 1 & 3: Pre-Specified Dense-Window [0.5, 2.5] Medians + Yukawa-Off Control
    ax = axs[0, 0]
    m1 = s6["model1_u2_d3_256D"]
    m3 = s6["model3_u2_d3_full_nonabelian_bf"]
    r1 = [x["r"] for x in m1["r_scan"]]
    ax.loglog(r1, [x["dense_window_21pt"]["comb_dF_median"] for x in m1["r_scan"]], "o-", color=C_ORANGE,
              label=f"M1 256D comb med. (slope {m1['slope_comb_dense21_median']:.2f})")
    ax.loglog(r1, [x["dense_window_21pt"]["fresh_dF_median"] for x in m1["r_scan"]], "s--", color=C_BLUE,
              label=f"M1 256D fresh med. (slope {m1['slope_fresh_dense21_median']:.2f})")
    s_l2 = m3["r_scan_Lambda2"]
    s_l3 = m3["r_scan_Lambda3"]
    r3 = [x["r"] for x in s_l2]
    r3_l3 = [x["r"] for x in s_l3]
    ax.loglog(r3, [x["dense_window_21pt"]["comb_dF_median"] for x in s_l2], "^-", color=C_PURPLE,
              label=r"M3 $D=3$ BF comb ($\Lambda_B=2$ med.)")
    ax.loglog(r3_l3, [x["dense_window_21pt"]["comb_dF_median"] for x in s_l3], "D", ms=5.0, color=C_DARK, zorder=6,
              label=r"M3 $D=3$ BF comb ($\Lambda_B=3$ med.)")
    ax.loglog(r3, [x["dense_window_21pt"]["fresh_dF_median"] for x in s_l2], "v:", color=C_SKY,
              label=r"M3 $D=3$ BF fresh ($\Lambda_B=2$ med.)")
    noyuk = m3["control_no_yukawa_r10"]
    ax.scatter([noyuk["r"]], [noyuk["comb_dF"]], marker="X", s=62, color=C_GREEN, zorder=7,
               label=r"M3 Yukawa-off comb ($r=10$, 3-pt)")
    ax.set_xlabel(r"Radial separation $r$")
    ax.set_ylabel(r"Window-median relative error $\delta_F$")
    ax.set_title(r"(a) Fixed-Background SYM Models 1 & 3 (Dense Window $[0.5,2.5]$)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.5)

    # (b) Selection-Rule-Matched vs. Generic Random Control (20 seeds, 41-pt dense window, M9 / Prop. 3)
    ax = axs[0, 1]
    sr = s6["selection_rule_matched_random_control"]
    sr_m = sr["selection_rule_matched_zero_gBg"]
    sr_g = sr["generic_nonzero_gBg"]
    dlts = [x["Delta"] for x in sr_m["by_delta"]]
    r_m_med = [x["ratio_pointwise_median_41pt"] for x in sr_m["by_delta"]]
    r_m_q10 = [x["ratio_pointwise_q10_41pt"] for x in sr_m["by_delta"]]
    r_m_q90 = [x["ratio_pointwise_q90_41pt"] for x in sr_m["by_delta"]]
    r_g_med = [x["ratio_pointwise_median_41pt"] for x in sr_g["by_delta"]]
    r_g_q10 = [x["ratio_pointwise_q10_41pt"] for x in sr_g["by_delta"]]
    r_g_q90 = [x["ratio_pointwise_q90_41pt"] for x in sr_g["by_delta"]]
    ax.loglog(dlts, r_m_med, "o-", color=C_ORANGE,
              label=rf"Matched $\langle g|B|g\rangle=0$ (tail slope {sr_m['slope_ratio_asymptotic_tail']:.2f})")
    ax.fill_between(dlts, r_m_q10, r_m_q90, color=C_ORANGE, alpha=0.18, label=r"Matched 10%–90% (20 seeds)")
    ax.loglog(dlts, r_g_med, "s--", color=C_BLUE,
              label=rf"Generic $\langle g|B|g\rangle\neq 0$ (slope {sr_g['slope_ratio_vs_Delta']:.2f})")
    ax.fill_between(dlts, r_g_q10, r_g_q90, color=C_BLUE, alpha=0.15)
    d_ref = np.array([8.0, 32.0])
    ax.loglog(d_ref, r_m_med[3] * (d_ref / dlts[3]) ** 2.0 * 0.65, ":", color=C_DARK, lw=1.3,
              label=r"Prop. 3 asymptote $\propto \Delta^2$")
    ax.set_xlabel(r"Bath energy gap $\Delta$ ($\varepsilon = 0.05$, 41-pt window $[0.5,2.5]$)")
    ax.set_ylabel(r"Median comb/fresh ratio $\delta_F^{\mathrm{comb}}/\delta_F^{\mathrm{fresh}}$")
    ax.set_title(r"(b) Selection-Rule-Matched vs. Generic Random Control (20 Seeds)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.9)

    # (c) Floor-Protected Rigidity Sweep Across Models 1-3 (parity-superselection-consistent EPE readout)
    ax = axs[1, 0]
    def extract_floor_pair(sweep_list: list[dict[str, float]], target_p: float = 0.25) -> tuple[float, float]:
        row = min(
            [w for w in sweep_list if w["state_kind"] == "parity_ss"],
            key=lambda w: abs(w["p_min"] - target_p),
        )
        return float(row["actual_trace_dist"]), float(row["bound_tau_half"])

    r_sw_m1 = [3.0, 5.0, 12.0, 20.0]
    m1_act, m1_bnd = zip(*[extract_floor_pair(m1["floor_protected_rigidity_sweeps"][f"r_{int(rv)}"], 0.25) for rv in r_sw_m1])
    m2_l4 = s6["model2_u2_d2_bf_coupled"]["r_scan_Lambda4"]
    r_sw_m2 = [x["r"] for x in m2_l4]
    m2_act, m2_bnd = zip(*[extract_floor_pair(x["floor_protected_rigidity_sweep"], 0.25) for x in m2_l4])
    r_sw_m3 = [x["r"] for x in s_l2]
    m3_act, m3_bnd = zip(*[extract_floor_pair(x["floor_protected_rigidity_sweep"], 0.25) for x in s_l2])

    ax.axhline(2.0, color="#666666", ls=":", lw=1.1, label=r"Trivial max distance $= 2$")
    ax.loglog(r_sw_m1, m1_bnd, "o--", color=C_ORANGE, mfc="white", mew=1.3, label=r"M1 Thm 2(e) bound ($p_{\min}=0.25$)")
    ax.loglog(r_sw_m1, m1_act, "o-", color=C_ORANGE, lw=2.0, label=r"M1 actual ($\rho_{\mathrm{SS}}$)")
    ax.loglog(r_sw_m2, m2_bnd, "s--", color=C_BLUE, mfc="white", mew=1.3, label=r"M2 ($\Lambda_B=4$) Thm 2(e) bound")
    ax.loglog(r_sw_m2, m2_act, "s-", color=C_BLUE, lw=2.0, label=r"M2 actual ($\rho_{\mathrm{SS}}$)")
    ax.loglog(r_sw_m3, m3_bnd, "^--", color=C_GREEN, mfc="white", mew=1.3, label=r"M3 ($\Lambda_B=2$) Thm 2(e) bound")
    ax.loglog(r_sw_m3, m3_act, "^-", color=C_GREEN, lw=2.0, label=r"M3 actual ($\rho_{\mathrm{SS}}$)")
    ax.set_xlabel(r"Radial separation $r$ (symmetric EPE readout, parity-SS $\rho_{\mathrm{SS}}$, $t=1.7$)")
    ax.set_ylabel(r"Normalized trace distance $\|\hat\sigma_0 - \hat\varphi_0\|_1$")
    ax.set_title(r"(c) Floor-Protected Rigidity Bridge Across Models 1–3 ($p_{\min}=0.25$)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.1, ncol=1, handlelength=2.8)

    # (d) Coherent t^2 comb growth vs. off-resonant Rabi-like fresh oscillations (Model 1, r=5)
    ax = axs[1, 1]
    ts = m1["time_scan_r5"]
    tvs = np.array([x["t"] for x in ts])
    c_ts = np.array([x["comb_dF"] for x in ts])
    f_ts = np.array([x["fresh_dF"] for x in ts])
    ax.semilogy(tvs, c_ts, "o-", ms=3.2, color=C_ORANGE,
                label=rf"Retained comb $\delta_F^{{\mathrm{{comb}}}}(t)$ ($t\in[1,6]$ fit $t^{{{m1['comb_short_time_t_exponent_r5']:.2f}}}$)")
    t_ref = np.array([1.0, 6.0])
    idx_ref = int(np.argmin(np.abs(tvs - 1.0)))
    ax.semilogy(t_ref, c_ts[idx_ref] * (t_ref / tvs[idx_ref]) ** 2.0, ":", color=C_DARK, lw=1.2, label=r"Reference $\propto t^2$ growth")
    ax.semilogy(tvs, f_ts, "s--", ms=3.2, color=C_BLUE, label=r"Fresh bath $\delta_F^{\mathrm{fresh}}(t)$ (Rabi-like osc.)")
    ax.axvspan(0.5, 2.5, color="#CCE5FF", alpha=0.22, label=r"Pre-specified window $t \in [0.5, 2.5]$")
    ax.set_ylim(4e-8, 1.4)
    ax.text(3.4, 1.3e-7, "Post-selected excited bath\n(comb/fresh scales $\\propto \\Delta^2 t^2$)",
            fontsize=7.3, color="#333333",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", alpha=0.92, edgecolor="#CCCCCC"))
    ax.set_xlabel(r"Step duration $t$ (Model 1: 256D $U(2), D=3$ at $r=5$)")
    ax.set_ylabel(r"Relative error $\delta_F(t)$")
    ax.set_title(r"(d) Coherent $t^2$ Comb Growth vs. Off-Resonant Fresh Oscillations")
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.65), frameon=True, framealpha=0.92, fontsize=6.6)

    fig.savefig(FIG_DIR / "fig4_sym_benchmarks_controls.pdf", format="pdf", bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)


# =============================================================================
# Main Entrypoint & Deterministic Serialization
# =============================================================================

def count_numeric_fields(obj: Any) -> int:
    if isinstance(obj, bool):
        return 0
    if isinstance(obj, (int, float)):
        return 1
    if isinstance(obj, dict):
        return sum(count_numeric_fields(v) for v in obj.values())
    if isinstance(obj, list):
        return sum(count_numeric_fields(v) for v in obj)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Paper 6 standalone verification & figure suite")
    parser.add_argument("--no-figures", action="store_true", help="Skip PDF figure generation")
    args = parser.parse_args()

    import platform
    import scipy
    import matplotlib

    t_start = time.perf_counter()
    results = {
        "metadata": {
            "seed": SEED,
            "single_threaded": True,
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "matplotlib_version": matplotlib.__version__,
            "platform": platform.platform(),
            "modules": ["S1", "S2", "S3", "S4", "S5", "S6"],
        },
        "S1_ward_bmn_tachyon": audit_s1_ward_bmn_tachyon(),
        "S2_fermionic_tilt_infall": audit_s2_fermionic_tilt_infall(),
        "S3_forward_rcpl": audit_s3_forward_rcpl(),
        "S4_bidirectional_rigidity": audit_s4_bidirectional_rigidity(),
        "S5_process_tensor_comb": audit_s5_process_tensor_comb(),
        "S6_autonomous_sym_comb": audit_s6_autonomous_sym_comb(),
    }

    n_fields = count_numeric_fields(results)
    assert n_fields >= 1000, f"Expected >= 1000 numeric fields, got {n_fields}"

    JSON_PATH.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(results, indent=2, sort_keys=True, allow_nan=False) + "\n"
    JSON_PATH.write_text(payload, encoding="utf-8", newline="\n")
    sha256 = hashlib.sha256(payload.encode("utf-8")).hexdigest()

    if not args.no_figures:
        print("[FIGS] Generating 4 vector PDF figures...")
        generate_figures(results)

    elapsed = time.perf_counter() - t_start
    print(f"\nALL 6 AUDIT MODULES PASSED (0 violations) in {elapsed:.2f}s.")
    print(f"Numeric fields serialized: {n_fields}")
    print(f"JSON output: {JSON_PATH}")
    print(f"JSON SHA-256: {sha256}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
