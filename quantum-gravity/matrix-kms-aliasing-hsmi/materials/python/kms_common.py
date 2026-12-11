#!/usr/bin/env python3
"""
Shared mathematical, conic-solver, and continuous-SOS utilities for the
deterministic 4-tier matrix-KMS/HSMI verification suite.

Provides:
- Single-threaded deterministic environment enforcement.
- Division-free right Gauss-Radau Schur-complement matrix KMS cone (`MatKMS(GR_m)`).
- Exact matrix KMS cone via `qics.cones.OpPerspecEpi(d, func="log", iscomplex=False)`.
- Time-reversal unitary diagonal realification for Hermitian operator blocks.
- Grid-error-free piecewise Chebyshev + Markov-Lukacs + Stieltjes continuous SOS
  real-time Schwinger-Keldysh comb solver using `np.sinc` kernels (zero `0/0` warnings).
- Canonical SHA-256 and numeric-leaf counting utilities.
"""

from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import json
import math
import os
import numpy as np
import scipy.sparse as sp
from scipy.special import roots_jacobi
import cvxpy as cp
import qics


def enforce_single_threaded():
    """Set single-threaded BLAS/OpenMP/hash determinism env vars."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"


def right_gauss_radau(m):
    """Return m-point right Gauss-Radau nodes/weights on [0, 1] with fixed node s_m = 1.

    Satisfies exact integration for polynomials of degree <= 2m - 2 and yields
    the rigorous outer rational lower bound r_m(x) <= -log(x) for all x > 0:
        r_m(x) = (1 - x) + sum_{j=0}^{m-2} c_j * (1 - x)^2 / ((1 - s_j) * x + s_j)
    where c_j = w_j * (1 - s_j) > 0.
    """
    if m < 2:
        raise ValueError(f"Right Gauss-Radau order m must be >= 2, got {m}")
    t_int, w_int = roots_jacobi(m - 1, 1, 0)
    s_int = 0.5 * (t_int + 1.0)
    c_int = 0.25 * w_int
    w_int_s = c_int / (1.0 - s_int)
    w_last = 1.0 - float(np.sum(w_int_s))
    s_all = np.append(s_int, 1.0)
    w_all = np.append(w_int_s, w_last)
    return s_int, c_int, s_all, w_all


def add_matkms_gr_constraints(A, B, C, beta, m=5):
    """Build division-free right Gauss-Radau matrix KMS constraints for CVXPY.

    Enforces:
        A >> 0, B >> 0,
        [[(1 - s_j) B + s_j A, A - B], [A - B, W_j]] >> 0  (j = 0..m-2),
        beta * C >> (A - B) + sum_{j=0}^{m-2} c_j * W_j,
    which is a division-free PSD-valid outer relaxation of beta * C >> P_{-log}(A, B).
    """
    d = A.shape[0]
    s_int, c_int, _, _ = right_gauss_radau(m)
    constraints = [A >> 0, B >> 0]
    diff = A - B
    rhs = diff
    for j in range(m - 1):
        sj = float(s_int[j])
        cj = float(c_int[j])
        Wj = cp.Variable((d, d), symmetric=True)
        mix = (1.0 - sj) * B + sj * A
        block = cp.bmat([[mix, diff], [diff, Wj]])
        constraints.append(block >> 0)
        rhs = rhs + cj * Wj
    constraints.append(beta * C - rhs >> 0)
    return constraints


def solve_cvxpy_clarabel(prob, tol=1e-8, max_iter=500):
    """Solve a CVXPY problem with CLARABEL and assert strict `optimal` status."""
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=tol,
        tol_gap_rel=tol,
        tol_feas=tol,
        max_iter=max_iter,
        verbose=False,
    )
    if prob.status != "optimal":
        raise RuntimeError(f"CLARABEL failed to reach optimal status: got {prob.status!r}")
    return float(prob.value)


def realify_hermitian_blocks(A, B, C, tr_signs):
    """Unitary diagonal realification U = diag(i^((1 - eta_j)/2)) for T-eigenbasis {O_j}.

    Given Hermitian (d x d) matrices A, B, C and time-reversal signs eta_j in {+1, -1},
    computes A_r = U^H A U, B_r = U^H B U, C_r = U^H C U and returns real symmetric
    matrices together with the maximum residual imaginary magnitude.
    """
    signs = np.asarray(tr_signs, dtype=int)
    u_diag = np.where(signs >= 0, 1.0 + 0.0j, 1.0j)
    U = np.diag(u_diag)
    Uh = U.conj().T
    Ar_c = Uh @ np.asarray(A, dtype=np.complex128) @ U
    Br_c = Uh @ np.asarray(B, dtype=np.complex128) @ U
    Cr_c = Uh @ np.asarray(C, dtype=np.complex128) @ U
    max_imag = float(
        max(
            np.max(np.abs(Ar_c.imag)),
            np.max(np.abs(Br_c.imag)),
            np.max(np.abs(Cr_c.imag)),
        )
    )
    Ar = 0.5 * (Ar_c.real + Ar_c.real.T)
    Br = 0.5 * (Br_c.real + Br_c.real.T)
    Cr = 0.5 * (Cr_c.real + Cr_c.real.T)
    return Ar, Br, Cr, max_imag


def _sym_vec(mat):
    """Full vectorization of a real symmetric matrix for QICS (compact=False)."""
    arr = np.asarray(mat, dtype=np.float64)
    arr = 0.5 * (arr + arr.T)
    return arr.reshape(-1)


class QicsProblemBuilder:
    """Exact conic program builder for QICS using `OpPerspecEpi(d, func="log", iscomplex=False)`.

    Standard QICS primal form:
        min  c^T x + offset
        s.t. b - A x = 0,
             h - G x in K.
    """

    def __init__(self, n_vars):
        self.n_vars = int(n_vars)
        self._eq_rows = []
        self._eq_rhs = []
        self._cone_G_blocks = []
        self._cone_h_blocks = []
        self._cones = []

    def add_eq(self, coeffs, rhs):
        """Enforce sum_i coeffs[i] * x_i = rhs."""
        row = np.zeros(self.n_vars, dtype=np.float64)
        for idx, val in coeffs.items():
            row[int(idx)] += float(val)
        self._eq_rows.append(row)
        self._eq_rhs.append(float(rhs))

    def add_ineq_ge(self, const_val, coeffs):
        """Enforce const_val + sum_i coeffs[i] * x_i >= 0."""
        G_blk = np.zeros((1, self.n_vars), dtype=np.float64)
        for idx, val in coeffs.items():
            G_blk[0, int(idx)] -= float(val)
        h_blk = np.array([float(const_val)], dtype=np.float64)
        self._cone_G_blocks.append(G_blk)
        self._cone_h_blocks.append(h_blk)
        self._cones.append(qics.cones.NonNegOrthant(1))

    def add_psd(self, M0, M_dict):
        """Enforce M0 + sum_i x_i * M_dict[i] >> 0 (real symmetric PSD cone)."""
        M0_arr = np.asarray(M0, dtype=np.float64)
        d = M0_arr.shape[0]
        h_blk = _sym_vec(M0_arr)
        G_blk = np.zeros((d * d, self.n_vars), dtype=np.float64)
        for idx, Mi in M_dict.items():
            G_blk[:, int(idx)] -= _sym_vec(Mi)
        self._cone_G_blocks.append(G_blk)
        self._cone_h_blocks.append(h_blk)
        self._cones.append(qics.cones.PosSemidefinite(d, iscomplex=False))

    def add_matkms(self, beta, A0, A_dict, B0, B_dict, C0, C_dict):
        """Enforce beta * C(x) >> P_{-log}(A(x), B(x)) via exact QICS OpPerspecEpi."""
        d = np.asarray(A0, dtype=np.float64).shape[0]
        beta_f = float(beta)
        h_T = _sym_vec(beta_f * np.asarray(C0, dtype=np.float64))
        h_X = _sym_vec(A0)
        h_Y = _sym_vec(B0)
        h_blk = np.concatenate([h_T, h_X, h_Y])

        G_blk = np.zeros((3 * d * d, self.n_vars), dtype=np.float64)
        for idx, Ci in C_dict.items():
            G_blk[0 : d * d, int(idx)] -= _sym_vec(beta_f * np.asarray(Ci, dtype=np.float64))
        for idx, Ai in A_dict.items():
            G_blk[d * d : 2 * d * d, int(idx)] -= _sym_vec(Ai)
        for idx, Bi in B_dict.items():
            G_blk[2 * d * d : 3 * d * d, int(idx)] -= _sym_vec(Bi)

        self._cone_G_blocks.append(G_blk)
        self._cone_h_blocks.append(h_blk)
        self._cones.append(qics.cones.OpPerspecEpi(d, func="log", iscomplex=False))

    def solve(self, obj_coeffs, sense="min", offset=0.0, tol_gap=1e-8, tol_feas=1e-8, max_iter=200):
        """Solve built QICS model and strictly assert `sol_status == 'optimal'`."""
        sign = 1.0 if sense == "min" else -1.0
        c = np.zeros((self.n_vars, 1), dtype=np.float64)
        for idx, val in obj_coeffs.items():
            c[int(idx), 0] += sign * float(val)

        if self._eq_rows:
            A_mat = sp.csc_matrix(np.vstack(self._eq_rows))
            b_vec = np.asarray(self._eq_rhs, dtype=np.float64).reshape(-1, 1)
        else:
            A_mat = None
            b_vec = None

        G_mat = sp.csc_matrix(np.vstack(self._cone_G_blocks))
        h_vec = np.concatenate(self._cone_h_blocks).reshape(-1, 1)

        model = qics.Model(
            c=c,
            A=A_mat,
            b=b_vec,
            G=G_mat,
            h=h_vec,
            cones=self._cones,
            offset=sign * float(offset),
        )
        solver = qics.Solver(
            model,
            max_iter=int(max_iter),
            tol_gap=float(tol_gap),
            tol_feas=float(tol_feas),
            verbose=0,
        )
        info = solver.solve()
        if info["sol_status"] != "optimal":
            raise RuntimeError(
                f"QICS failed to reach optimal status: got {info['sol_status']!r}, "
                f"exit={info.get('exit_status')!r}, iter={info.get('num_iter')}"
            )
        opt_val = float(sign * info["p_obj"])
        x_opt = np.asarray(info["s_opt"][0], dtype=np.float64) if "x_opt" not in info else np.asarray(info["x_opt"], dtype=np.float64).reshape(-1)
        return opt_val, x_opt, {
            "sol_status": str(info["sol_status"]),
            "num_iter": int(info["num_iter"]),
            "p_obj": float(opt_val),
            "d_obj": float(sign * info["d_obj"]),
            "gap": float(abs(info["p_obj"] - info["d_obj"])),
        }


# ---------------------------------------------------------------------------
# Grid-error-free Piecewise Chebyshev + Markov-Lukacs + Stieltjes Continuous SOS
# ---------------------------------------------------------------------------

def eval_sk_kernel(kernel, u, t):
    """Evaluate continuous SK real-time kernel f(u) for u >= 0 with zero 0/0 warnings.

    Kernels:
      - 'C':  cos(sqrt(u) * t)
      - 'GR': t * np.sinc(np.sqrt(u) * t / np.pi)
      - 'W':  (t**2) * (np.sinc(0.5 * np.sqrt(u) * t / np.pi) ** 2)
    """
    u_arr = np.asarray(u, dtype=np.float64)
    su = np.sqrt(np.maximum(u_arr, 0.0))
    if kernel == "C":
        return np.cos(su * t)
    if kernel == "GR":
        return t * np.sinc(su * t / np.pi)
    if kernel == "W":
        return (t ** 2) * (np.sinc(0.5 * su * t / np.pi) ** 2)
    raise ValueError(f"Unknown SK kernel: {kernel!r}")


def _kernel_cheb_err_bound(kernel, a, b, deg, t):
    """Rigorous closed-form analytic uniform error bound for degree-`deg` Chebyshev
    interpolation of f(u) on [a, b] subset [0, infinity), derived from the global
    spherical-Bessel derivative envelope |f^{(k)}(u)| <= |f^{(k)}(0)| for all u >= 0.
    """
    k = deg + 1
    width = float(b - a)
    num = (width ** k) * (float(t) ** (2 * k))
    denom_pow = float(2 ** (2 * deg + 1))
    if kernel == "C":
        return num / (denom_pow * math.factorial(2 * k))
    if kernel == "GR":
        return (num * float(t)) / (denom_pow * math.factorial(2 * k + 1))
    if kernel == "W":
        return (2.0 * num * (float(t) ** 2)) / (denom_pow * math.factorial(2 * k + 2))
    raise ValueError(f"Unknown SK kernel: {kernel!r}")


def _kernel_tail_bounds(kernel, u_max, t):
    """Exact global analytic lower/upper envelope [f_tail_min, f_tail_max] for u >= u_max."""
    if kernel == "C":
        return -1.0, 1.0
    if kernel == "GR":
        bound = min(float(t), 1.0 / math.sqrt(float(u_max)))
        return -bound, bound
    if kernel == "W":
        hi = min(float(t) ** 2, 4.0 / float(u_max))
        return 0.0, hi
    raise ValueError(f"Unknown SK kernel: {kernel!r}")


def _cheb_monomial_on_unit(kernel, a, b, deg, t):
    """Compute monomial coefficients q(s) = sum_{r=0}^deg q_r s^r on s in [0, 1]
    interpolating f(a + (b - a) s) at the (deg + 1) Chebyshev nodes, plus its
    rigorous analytic uniform error bound eps_cheb >= sup_{u in [a,b]} |f(u) - q((u-a)/(b-a))|.
    """
    j = np.arange(deg + 1, dtype=np.float64)
    # Chebyshev nodes on [-1, 1] -> s in [0, 1]
    x_nodes = np.cos((2.0 * j + 1.0) * np.pi / (2.0 * (deg + 1)))
    s_nodes = 0.5 * (x_nodes + 1.0)
    u_nodes = a + (b - a) * s_nodes
    f_nodes = eval_sk_kernel(kernel, u_nodes, t)

    # Chebyshev expansion coefficients c_n in T_n(2s - 1)
    cheb_coeffs = np.zeros(deg + 1, dtype=np.float64)
    for n in range(deg + 1):
        Tn = np.cos(n * (2.0 * j + 1.0) * np.pi / (2.0 * (deg + 1)))
        scale = 1.0 / (deg + 1) if n == 0 else 2.0 / (deg + 1)
        cheb_coeffs[n] = scale * float(np.dot(f_nodes, Tn))

    # Convert sum c_n T_n(2s - 1) to exact monomial basis in s in [0, 1]
    # T_0(2s-1) = 1, T_1(2s-1) = 2s - 1, T_{n+1} = 2(2s-1)T_n - T_{n-1}
    T_prev = np.zeros(deg + 1, dtype=np.float64)
    T_prev[0] = 1.0
    T_curr = np.zeros(deg + 1, dtype=np.float64)
    T_curr[0] = -1.0
    if deg >= 1:
        T_curr[1] = 2.0

    q_s = cheb_coeffs[0] * T_prev
    if deg >= 1:
        q_s = q_s + cheb_coeffs[1] * T_curr
    for n in range(2, deg + 1):
        # 2(2s - 1) T_curr - T_prev = 4 s T_curr - 2 T_curr - T_prev
        T_next = np.zeros(deg + 1, dtype=np.float64)
        T_next[1:] += 4.0 * T_curr[:-1]
        T_next -= 2.0 * T_curr
        T_next -= T_prev
        q_s = q_s + cheb_coeffs[n] * T_next
        T_prev, T_curr = T_curr, T_next

    eps_cheb = _kernel_cheb_err_bound(kernel, a, b, deg, t)
    return q_s, float(eps_cheb)


def _binomial_shift_matrix(a, L, M, deg_out):
    """Matrix S of shape (deg_out + 1, M + 1) mapping polynomial coefficients c_k of
    P(u) = sum_{k=0}^M c_k u^k to monomial coefficients of P(a + L * s) in s.
    """
    S = np.zeros((deg_out + 1, M + 1), dtype=np.float64)
    for k in range(M + 1):
        for r in range(k + 1):
            S[r, k] = math.comb(k, r) * (float(a) ** (k - r)) * (float(L) ** r)
    return S


def _add_markov_lukacs_unit_sos(poly_exprs, constraints, gram_vars, eps_psd=0.0):
    """Enforce polynomial sum_{r=0}^D poly_exprs[r] * s^r >= 0 for ALL s in [0, 1]
    via exact Markov-Lukacs SOS representation on [0, 1].
    Returns (kind, D, Q0, Q1) for post-solve algebraic reconstruction audit.
    """
    D = len(poly_exprs) - 1
    if D % 2 == 0:
        ell = D // 2
        Q0 = cp.Variable((ell + 1, ell + 1), symmetric=True)
        constraints.append((Q0 - eps_psd * np.eye(ell + 1)) >> 0 if eps_psd > 0.0 else (Q0 >> 0))
        gram_vars.append(Q0)
        if ell >= 1:
            Q1 = cp.Variable((ell, ell), symmetric=True)
            constraints.append((Q1 - eps_psd * np.eye(ell)) >> 0 if eps_psd > 0.0 else (Q1 >> 0))
            gram_vars.append(Q1)
        else:
            Q1 = None

        # Match coefficient of s^r for r = 0..D:
        # sum_{i+j=r} Q0[i,j] + sum_{i+j=r-1} Q1[i,j] - sum_{i+j=r-2} Q1[i,j]
        for r in range(D + 1):
            terms = []
            for i in range(ell + 1):
                j = r - i
                if 0 <= j <= ell:
                    terms.append(Q0[i, j])
            if Q1 is not None:
                for i in range(ell):
                    j1 = (r - 1) - i
                    if 0 <= j1 < ell:
                        terms.append(Q1[i, j1])
                    j2 = (r - 2) - i
                    if 0 <= j2 < ell:
                        terms.append(-Q1[i, j2])
            constraints.append(poly_exprs[r] == cp.sum(terms))
        return ("ml_even", D, Q0, Q1)
    else:
        ell = (D - 1) // 2
        Q0 = cp.Variable((ell + 1, ell + 1), symmetric=True)
        Q1 = cp.Variable((ell + 1, ell + 1), symmetric=True)
        if eps_psd > 0.0:
            I_ml = eps_psd * np.eye(ell + 1)
            constraints.extend([(Q0 - I_ml) >> 0, (Q1 - I_ml) >> 0])
        else:
            constraints.extend([Q0 >> 0, Q1 >> 0])
        gram_vars.extend([Q0, Q1])
        # s * sigma_0(s) + (1 - s) * sigma_1(s)
        for r in range(D + 1):
            terms = []
            for i in range(ell + 1):
                j0 = (r - 1) - i
                if 0 <= j0 <= ell:
                    terms.append(Q0[i, j0])
                j1 = r - i
                if 0 <= j1 <= ell:
                    terms.append(Q1[i, j1])
                j2 = (r - 1) - i
                if 0 <= j2 <= ell:
                    terms.append(-Q1[i, j2])
            constraints.append(poly_exprs[r] == cp.sum(terms))
        return ("ml_odd", D, Q0, Q1)


def _add_stieltjes_halfline_sos(poly_exprs, constraints, gram_vars, eps_psd=0.0):
    """Enforce polynomial sum_{r=0}^D poly_exprs[r] * v^r >= 0 for ALL v in [0, infinity)
    via exact Stieltjes SOS representation sigma_0(v) + v * sigma_1(v).
    Returns (kind, D, Q0, Q1) for post-solve algebraic reconstruction audit.
    """
    D = len(poly_exprs) - 1
    d0 = D // 2
    d1 = (D - 1) // 2
    Q0 = cp.Variable((d0 + 1, d0 + 1), symmetric=True)
    constraints.append((Q0 - eps_psd * np.eye(d0 + 1)) >> 0 if eps_psd > 0.0 else (Q0 >> 0))
    gram_vars.append(Q0)
    Q1 = None
    if d1 >= 0:
        Q1 = cp.Variable((d1 + 1, d1 + 1), symmetric=True)
        constraints.append((Q1 - eps_psd * np.eye(d1 + 1)) >> 0 if eps_psd > 0.0 else (Q1 >> 0))
        gram_vars.append(Q1)

    for r in range(D + 1):
        terms = []
        for i in range(d0 + 1):
            j0 = r - i
            if 0 <= j0 <= d0:
                terms.append(Q0[i, j0])
        if Q1 is not None:
            for i in range(d1 + 1):
                j1 = (r - 1) - i
                if 0 <= j1 <= d1:
                    terms.append(Q1[i, j1])
        constraints.append(poly_exprs[r] == cp.sum(terms))
    return ("stieltjes", D, Q0, Q1)


def _reconstruct_sos_poly(kind, D, Q0_val, Q1_val):
    """Reconstruct exact polynomial coefficients directly from numerical Gram matrices."""
    Q0 = 0.5 * (Q0_val + Q0_val.T)
    Q1 = None if Q1_val is None else 0.5 * (Q1_val + Q1_val.T)
    out = np.zeros(D + 1, dtype=np.float64)
    if kind == "ml_even":
        ell = D // 2
        for r in range(D + 1):
            val = 0.0
            for i in range(ell + 1):
                j = r - i
                if 0 <= j <= ell:
                    val += float(Q0[i, j])
            if Q1 is not None:
                for i in range(ell):
                    j1 = (r - 1) - i
                    if 0 <= j1 < ell:
                        val += float(Q1[i, j1])
                    j2 = (r - 2) - i
                    if 0 <= j2 < ell:
                        val -= float(Q1[i, j2])
            out[r] = val
    elif kind == "ml_odd":
        ell = (D - 1) // 2
        for r in range(D + 1):
            val = 0.0
            for i in range(ell + 1):
                j0 = (r - 1) - i
                if 0 <= j0 <= ell:
                    val += float(Q0[i, j0])
                j1 = r - i
                if 0 <= j1 <= ell:
                    val += float(Q1[i, j1])
                j2 = (r - 1) - i
                if 0 <= j2 <= ell:
                    val -= float(Q1[i, j2])
            out[r] = val
    elif kind == "stieltjes":
        d0 = D // 2
        d1 = (D - 1) // 2
        for r in range(D + 1):
            val = 0.0
            for i in range(d0 + 1):
                j0 = r - i
                if 0 <= j0 <= d0:
                    val += float(Q0[i, j0])
            if Q1 is not None:
                for i in range(d1 + 1):
                    j1 = (r - 1) - i
                    if 0 <= j1 <= d1:
                        val += float(Q1[i, j1])
            out[r] = val
    else:
        raise ValueError(f"Unknown SOS kind: {kind!r}")
    return out


def _kernel_origin_decimal(kernel, t):
    """Exact Decimal value of k(0) for kernel in {'C', 'GR', 'W'}."""
    t_dec = Decimal(str(float(t)))
    if kernel == "C":
        return Decimal(1)
    if kernel == "GR":
        return t_dec
    if kernel == "W":
        return t_dec * t_dec
    raise ValueError(f"Unknown SK kernel: {kernel!r}")


def _kernel_k2_global_bound(kernel, t):
    """Rigorous closed-form global upper bound on |k''(u)| over all u >= 0."""
    tf = float(t)
    if kernel == "C":
        return (tf ** 4) / 12.0
    if kernel == "GR":
        return (tf ** 5) / 30.0
    if kernel == "W":
        return (tf ** 6) / 180.0
    raise ValueError(f"Unknown SK kernel: {kernel!r}")


def _check_leading_tail_sign_decimal(coeffs, sgn):
    """Return True iff the polynomial is constant or its highest nonzero coeff satisfies sgn * c_k > 0."""
    sgn_d = Decimal(int(sgn))
    for k in range(len(coeffs) - 1, 0, -1):
        ck = Decimal(str(float(coeffs[k])))
        if ck != 0:
            return (sgn_d * ck) > 0
    return len(coeffs) >= 1


def _exact_tail_lower_bound_decimal(coeffs, kernel, t, u_cut, sgn):
    """Rigorous analytic lower bound on g(u) = sgn * (P(u) - k(u)) over ALL u in [u_cut, infinity)
    computed in 60-digit Decimal arithmetic.
    """
    with localcontext() as ctx:
        ctx.prec = 60
        sgn_d = Decimal(int(sgn))
        t_dec = Decimal(str(float(t)))
        u_dec = Decimal(str(float(u_cut)))
        c_dec = [Decimal(str(float(x))) for x in coeffs]
        M = len(c_dec) - 1

        # Exact outward analytic envelope f_tail_bound on [u_cut, infinity)
        if kernel == "C":
            f_bound = Decimal(1) if sgn > 0 else Decimal(-1)
        elif kernel == "GR":
            inv_sq = Decimal(1) / u_dec.sqrt() + Decimal("1e-40")
            bnd = t_dec if t_dec <= inv_sq else inv_sq
            f_bound = bnd if sgn > 0 else -bnd
        elif kernel == "W":
            hi_w = Decimal(4) / u_dec + Decimal("1e-40")
            t2 = t_dec * t_dec
            f_bound = (t2 if t2 <= hi_w else hi_w) if sgn > 0 else Decimal(0)
        else:
            raise ValueError(f"Unknown SK kernel: {kernel!r}")

        # Expand q(v) = sgn * (P(u_cut + v) - f_bound) = sum_{r=0}^M q_r v^r for v >= 0
        q = [Decimal(0)] * (M + 1)
        for k in range(M + 1):
            ck = c_dec[k]
            if ck == 0:
                continue
            for r in range(k + 1):
                q[r] += sgn_d * Decimal(math.comb(k, r)) * ck * (u_dec ** (k - r))
        q[0] -= sgn_d * f_bound

        # Trim trailing exact zeros
        deg = M
        while deg > 0 and q[deg] == 0:
            deg -= 1
        if deg == 0:
            return q[0]
        if q[deg] < 0:
            return Decimal("-1e30")
        if all(q[r] >= 0 for r in range(1, deg + 1)):
            return q[0]

        def _eval_q(v_d):
            acc = q[deg]
            for r in range(deg - 1, -1, -1):
                acc = acc * v_d + q[r]
            return acc

        candidates = [Decimal(0)]
        if deg == 2:
            v_vert = -q[1] / (Decimal(2) * q[2])
            if v_vert > 0:
                candidates.append(v_vert)
            min_q = min(_eval_q(v) for v in candidates) - Decimal("1e-35") * (Decimal(1) + abs(q[0]))
            return min_q
        if deg == 3:
            # q'(v) = q_1 + 2 q_2 v + 3 q_3 v^2 = 0
            a3 = Decimal(3) * q[3]
            b3 = Decimal(2) * q[2]
            c3 = q[1]
            disc = b3 * b3 - Decimal(4) * a3 * c3
            if disc >= 0:
                sq = disc.sqrt()
                for vr in ((-b3 - sq) / (Decimal(2) * a3), (-b3 + sq) / (Decimal(2) * a3)):
                    if vr > 0:
                        candidates.append(vr)
            min_q = min(_eval_q(v) for v in candidates) - Decimal("1e-35") * (Decimal(1) + abs(q[0]))
            return min_q

        # General deg >= 4 fallback: companion-matrix positive roots of q'(v) + Decimal Newton polish
        qp_desc = [float(Decimal(r) * q[r]) for r in range(deg, 0, -1)]
        roots = np.roots(qp_desc)
        for rt in roots:
            if abs(rt.imag) < 1e-6 and rt.real > 0.0:
                v_d = Decimal(str(float(rt.real)))
                for _ in range(15):
                    val_p = Decimal(0)
                    val_pp = Decimal(0)
                    for r in range(deg, 0, -1):
                        val_p = val_p * v_d + Decimal(r) * q[r]
                        if r >= 2:
                            val_pp = val_pp * v_d + Decimal(r * (r - 1)) * q[r]
                    if val_pp == 0:
                        break
                    v_d = v_d - val_p / val_pp
                if v_d > 0:
                    candidates.append(v_d)
        return min(_eval_q(v) for v in candidates) - Decimal("1e-10") * (Decimal(1) + abs(q[0]))


def _verify_global_sos_poly(coeffs, kernel, t, u_max, side):
    """Independently certify g(u) = sgn * (P(u) - k(u)) over ALL u in [0, infinity):
      1. Exact Decimal origin check at u = 0.
      2. Exact Decimal leading-tail-coefficient sign check.
      3. Rigorous continuous subinterval curvature-certified lower bound on [0, U_cut]
         (U_cut = max(u_max, 256.0)) using exact Taylor |k''(u)| + |P''(u)| bounds.
      4. Rigorous 60-digit Decimal analytic tail lower bound on [U_cut, infinity).
    """
    sgn = 1 if side == "upper" else -1
    with localcontext() as ctx:
        ctx.prec = 60
        k0_dec = _kernel_origin_decimal(kernel, t)
        origin_margin_dec = Decimal(sgn) * (Decimal(str(float(coeffs[0]))) - k0_dec)
    lead_ok = _check_leading_tail_sign_decimal(coeffs, sgn)

    u_cut = max(float(u_max), 256.0)
    n_grid = 64000
    u_grid = np.linspace(0.0, u_cut, n_grid + 1)
    du = u_cut / float(n_grid)
    u_right = u_grid[1:]

    k_vals = eval_sk_kernel(kernel, u_grid, float(t))
    M = len(coeffs) - 1
    p_vals = np.zeros_like(u_grid)
    for k in range(M, -1, -1):
        p_vals = p_vals * u_grid + float(coeffs[k])
    g_vals = (p_vals - k_vals) if sgn > 0 else (k_vals - p_vals)
    mesh_min = float(np.min(g_vals))

    # Exact closed-form 2nd-derivative upper bound |g''(u)| <= |P''(u)| + |k''(u)| on [u_i, u_{i+1}]
    k2_k = _kernel_k2_global_bound(kernel, t)
    k2_p = np.zeros_like(u_right)
    for k in range(2, M + 1):
        k2_p = k2_p + float(k * (k - 1)) * abs(float(coeffs[k])) * (u_right ** (k - 2))
    k2_tot = k2_p + k2_k

    # Explicit IEEE-754 float64 evaluation roundoff buffer + 1e-11 conservative margin
    p_abs_hi = np.zeros_like(u_right)
    for k in range(M + 1):
        p_abs_hi = p_abs_hi + abs(float(coeffs[k])) * (u_right ** k)
    k_abs_hi = np.maximum(np.abs(k_vals[:-1]), np.abs(k_vals[1:]))
    fp_buf = 1e-11 + 64.0 * np.finfo(np.float64).eps * (p_abs_hi + k_abs_hi + 1.0)
    seg_lb = np.minimum(g_vals[:-1], g_vals[1:]) - 0.125 * (du ** 2) * k2_tot - fp_buf
    interval_lb = float(np.min(seg_lb))

    tail_lb_dec = _exact_tail_lower_bound_decimal(coeffs, kernel, t, u_cut, sgn)
    tail_lb = float(tail_lb_dec)
    global_margin = min(float(origin_margin_dec), interval_lb, tail_lb)

    return {
        "origin_margin_dec": origin_margin_dec,
        "tail_leading_sign_ok": lead_ok,
        "mesh_min_margin": mesh_min,
        "interval_certified_margin": interval_lb,
        "tail_certified_margin": tail_lb,
        "global_certified_margin": global_margin,
        "u_cut": u_cut,
    }


def _eval_certified_dual_obj_decimal(coeffs, moment_bounds, side):
    """Re-evaluate certified dual objective directly from exported polynomial coefficients
    and moment bounds in exact 60-digit Decimal AND exact binary64 Fraction arithmetic,
    rounded outward to IEEE-754 float64 so BOTH decimal-string and binary64 interpretations
    have zero inward rounding discrepancy.
    """
    with localcontext() as ctx:
        ctx.prec = 60
        acc_dec = Decimal(0)
        acc_frac = Fraction(0, 1)
        for ck_f, (lo_f, hi_f) in zip(coeffs, moment_bounds):
            cf_val = float(ck_f)
            lo_val = float(lo_f)
            hi_val = float(hi_f)
            ck_d = Decimal(str(cf_val))
            lo_d = Decimal(str(lo_val))
            hi_d = Decimal(str(hi_val))
            ck_r = Fraction(cf_val)
            lo_r = Fraction(lo_val)
            hi_r = Fraction(hi_val)
            if side == "lower":
                acc_dec += ck_d * (lo_d if ck_d >= 0 else hi_d)
                acc_frac += ck_r * (lo_r if ck_r >= 0 else hi_r)
            else:
                acc_dec += ck_d * (hi_d if ck_d >= 0 else lo_d)
                acc_frac += ck_r * (hi_r if ck_r >= 0 else lo_r)
        val_f = float(acc_dec)
        if side == "lower":
            while (
                Decimal(str(val_f)) > acc_dec
                or Decimal(val_f) > acc_dec
                or Fraction(val_f) > acc_frac
            ):
                val_f = math.nextafter(val_f, -math.inf)
        else:
            while (
                Decimal(str(val_f)) < acc_dec
                or Decimal(val_f) < acc_dec
                or Fraction(val_f) < acc_frac
            ):
                val_f = math.nextafter(val_f, math.inf)
        return float(val_f)


def solve_continuous_sos_sk(
    kernel,
    t,
    moment_bounds,
    u_max=64.0,
    n_segments=4,
    poly_deg=10,
    tol=1e-8,
    max_iter=500,
):
    """Grid-error-free continuous-frequency SOS lower & upper bounds on
        I(f) = int_0^inf f(u) d rho(u)
    over all positive Borel measures rho on [0, infinity) whose moments satisfy
        moment_bounds[k][0] <= int_0^inf u^k d rho(u) <= moment_bounds[k][1],  k = 0..M.

    Applies strict SDP interiorization (`pad_sdp`, `eps_psd`), explicit leading-term sign
    constraints, and a rigorous post-solver exact-Decimal + continuous-interval + analytic-tail
    global [0, infinity) repair and certification pass, re-evaluating the returned `lower`/`upper`
    objectives directly from the certified exported polynomial in exact Decimal arithmetic.
    """
    M = len(moment_bounds) - 1
    if M < 1:
        raise ValueError("Continuous SOS requires at least 2 moments (M >= 1).")
    D_seg = max(int(poly_deg), M)
    if D_seg % 2 == 1:
        D_seg += 1

    # Partition [0, u_max] into n_segments uniform intervals (rescaled to [0, 1])
    edges = np.linspace(0.0, float(u_max), int(n_segments) + 1)
    seg_data = []
    max_cheb_err = 0.0
    for seg_idx in range(int(n_segments)):
        a = float(edges[seg_idx])
        b = float(edges[seg_idx + 1])
        q_s, eps_cheb = _cheb_monomial_on_unit(kernel, a, b, D_seg, float(t))
        S_mat = _binomial_shift_matrix(a, b - a, M, D_seg)
        seg_data.append((a, b, q_s, eps_cheb, S_mat))
        max_cheb_err = max(max_cheb_err, eps_cheb)

    f_tail_min, f_tail_max = _kernel_tail_bounds(kernel, float(u_max), float(t))
    # Rescale tail u = u_max * (1 + v), v >= 0, for conditioning
    S_tail = _binomial_shift_matrix(float(u_max), float(u_max), M, M)
    # Rescale moment variables internally by u_scale^k so polynomial coefficients stay O(1)
    u_scale = max(1.0, float(u_max) / 4.0)
    scale_pows = np.array([u_scale ** (-k) for k in range(M + 1)], dtype=np.float64)

    lo_vec = np.array([float(b[0]) for b in moment_bounds], dtype=np.float64)
    hi_vec = np.array([float(b[1]) for b in moment_bounds], dtype=np.float64)

    def _solve_one_side(side):
        sgn = 1 if side == "upper" else -1
        best_attempt = None
        for pad_sdp, eps_psd in ((5e-7, 1e-7), (5e-6, 1e-6), (2e-5, 5e-6)):
            c_pos = cp.Variable(M + 1, nonneg=True)
            c_neg = cp.Variable(M + 1, nonneg=True)
            # Actual polynomial coefficients c_k = (c_pos[k] - c_neg[k]) * scale_pows[k]
            c_raw = cp.multiply(scale_pows, c_pos - c_neg)
            constraints = []
            # Explicit leading-term sign constraint so tail cannot flip sign at large u
            if side == "upper":
                constraints.append(c_neg[M] == 0.0)
            else:
                constraints.append(c_pos[M] == 0.0)
            gram_vars = []
            sos_blocks = []

            for _, _, q_s, eps_cheb, S_mat in seg_data:
                p_s = S_mat @ c_raw
                if side == "lower":
                    # (q_s - eps_cheb - pad_sdp) - P(a + L s) >= 0 on [0, 1]
                    rhs_vec = q_s.copy()
                    rhs_vec[0] -= (eps_cheb + pad_sdp)
                    diff_expr = [rhs_vec[r] - p_s[r] for r in range(D_seg + 1)]
                else:
                    # P(a + L s) - (q_s + eps_cheb + pad_sdp) >= 0 on [0, 1]
                    rhs_vec = q_s.copy()
                    rhs_vec[0] += (eps_cheb + pad_sdp)
                    diff_expr = [p_s[r] - rhs_vec[r] for r in range(D_seg + 1)]
                blk = _add_markov_lukacs_unit_sos(diff_expr, constraints, gram_vars, eps_psd=eps_psd)
                sos_blocks.append((blk, rhs_vec, S_mat, "seg"))

            p_tail = S_tail @ c_raw
            if side == "lower":
                f_t_pad = f_tail_min - pad_sdp
                tail_expr = [
                    (f_t_pad - p_tail[0]) if r == 0 else (-p_tail[r])
                    for r in range(M + 1)
                ]
                obj = cp.Maximize(
                    cp.sum(cp.multiply(scale_pows * lo_vec, c_pos) - cp.multiply(scale_pows * hi_vec, c_neg))
                )
                tail_rhs = np.zeros(M + 1, dtype=np.float64)
                tail_rhs[0] = f_t_pad
            else:
                f_t_pad = f_tail_max + pad_sdp
                tail_expr = [
                    (p_tail[0] - f_t_pad) if r == 0 else p_tail[r]
                    for r in range(M + 1)
                ]
                obj = cp.Minimize(
                    cp.sum(cp.multiply(scale_pows * hi_vec, c_pos) - cp.multiply(scale_pows * lo_vec, c_neg))
                )
                tail_rhs = np.zeros(M + 1, dtype=np.float64)
                tail_rhs[0] = f_t_pad

            tail_blk = _add_stieltjes_halfline_sos(tail_expr, constraints, gram_vars, eps_psd=eps_psd)
            sos_blocks.append((tail_blk, tail_rhs, S_tail, "tail"))

            prob = cp.Problem(obj, constraints)
            raw_val = solve_cvxpy_clarabel(prob, tol=tol, max_iter=max_iter)

            c_sol = np.asarray(c_raw.value, dtype=np.float64)
            gram_mats = []
            for kind, D_b, Q0_v, Q1_v in (b[0] for b in sos_blocks):
                Q0_m = 0.5 * (Q0_v.value + Q0_v.value.T)
                Q1_m = None if Q1_v is None else 0.5 * (Q1_v.value + Q1_v.value.T)
                gram_mats.append((kind, D_b, Q0_m, Q1_m))
            min_gram_eig = float(
                min(
                    min(
                        float(np.min(np.linalg.eigvalsh(Q0_m))),
                        float("inf") if Q1_m is None else float(np.min(np.linalg.eigvalsh(Q1_m))),
                    )
                    for _, _, Q0_m, Q1_m in gram_mats
                )
            )
            best_attempt = (raw_val, c_sol, sos_blocks, gram_mats, min_gram_eig, pad_sdp)
            if min_gram_eig >= 0.0:
                break

        raw_val, c_sol, sos_blocks, gram_mats, min_gram_eig, pad_used = best_attempt
        if min_gram_eig < 0.0:
            raise RuntimeError(
                f"SOS Gram PSD certification failed for {kernel} t={t} {side}: min_gram_eig={min_gram_eig}"
            )

        # Post-solver exact Decimal & continuous [0, infinity) repair pass
        c_cert = [float(x) for x in c_sol]
        # 1) Enforce exact leading tail coefficient sign from top down
        for k in range(M, 0, -1):
            if c_cert[k] == 0.0:
                continue
            if sgn * c_cert[k] < 0.0:
                c_cert[k] = 0.0
            else:
                break

        # 2) Verify global [0, infinity) margin (exact Decimal origin + curvature interval + analytic tail)
        ver = _verify_global_sos_poly(c_cert, kernel, t, u_max, side)
        shift_delta = 0.0
        if ver["global_certified_margin"] < 1e-10:
            shift_delta = float(2e-9 - ver["global_certified_margin"])
            with localcontext() as ctx:
                ctx.prec = 60
                c_cert[0] = float(Decimal(str(c_cert[0])) + Decimal(sgn) * Decimal(str(shift_delta)))
            # Shifting c_cert[0] outward preserves exact SOS identity & Gram PSD-ness by adding shift_delta * e_0 e_0^T
            for kind, _, Q0_m, Q1_m in gram_mats:
                Q0_m[0, 0] += shift_delta
                if kind == "ml_odd" and Q1_m is not None:
                    Q1_m[0, 0] += shift_delta
            min_gram_eig = float(
                min(
                    min(
                        float(np.min(np.linalg.eigvalsh(Q0_m))),
                        float("inf") if Q1_m is None else float(np.min(np.linalg.eigvalsh(Q1_m))),
                    )
                    for _, _, Q0_m, Q1_m in gram_mats
                )
            )
            ver = _verify_global_sos_poly(c_cert, kernel, t, u_max, side)

        if not (
            ver["origin_margin_dec"] > 0
            and ver["tail_leading_sign_ok"]
            and ver["interval_certified_margin"] > 0.0
            and ver["tail_certified_margin"] > 0.0
            and ver["global_certified_margin"] > 0.0
            and min_gram_eig >= 0.0
        ):
            raise RuntimeError(
                f"Post-solver global SOS certification failed for {kernel} t={t} {side}: {ver}, min_gram_eig={min_gram_eig}"
            )

        # Independent algebraic SOS coefficient-matching residual across all segments + tail
        c_cert_arr = np.asarray(c_cert, dtype=np.float64)
        max_sos_coeff_rel_err = 0.0
        for (kind, D_b, Q0_m, Q1_m), (_, rhs_vec, S_m, _) in zip(gram_mats, sos_blocks):
            p_num = S_m @ c_cert_arr
            target = (rhs_vec - p_num) if side == "lower" else (p_num - rhs_vec)
            rec = _reconstruct_sos_poly(kind, D_b, Q0_m, Q1_m)
            denom = max(1.0, float(np.max(np.abs(target))))
            max_sos_coeff_rel_err = max(max_sos_coeff_rel_err, float(np.max(np.abs(target - rec))) / denom)

        # Re-evaluate certified dual bound directly from exported c_cert in exact Decimal (outward)
        cert_val = _eval_certified_dual_obj_decimal(c_cert, moment_bounds, side)

        cert = {
            "poly_coeffs_u": [float(x) for x in c_cert],
            "min_gram_eig": min_gram_eig,
            "sos_coeff_rel_err": max_sos_coeff_rel_err,
            "mesh_min_margin": ver["mesh_min_margin"],
            "origin_margin_dec": float(ver["origin_margin_dec"]),
            "interval_certified_margin": ver["interval_certified_margin"],
            "tail_certified_margin": ver["tail_certified_margin"],
            "global_certified_margin": ver["global_certified_margin"],
            "tail_leading_sign_ok": ver["tail_leading_sign_ok"],
            "post_repair_shift": shift_delta,
            "pad_sdp_used": float(pad_used),
            "raw_clarabel_obj": float(raw_val),
            "certified_dual_obj": float(cert_val),
        }
        return float(cert_val), cert

    lo_val, lo_cert = _solve_one_side("lower")
    hi_val, hi_cert = _solve_one_side("upper")
    return {
        "kernel": str(kernel),
        "t": float(t),
        "moment_bounds": [[float(b[0]), float(b[1])] for b in moment_bounds],
        "lower": lo_val,
        "upper": hi_val,
        "width": float(hi_val - lo_val),
        "u_max": float(u_max),
        "n_segments": int(n_segments),
        "poly_deg": int(D_seg),
        "max_cheb_err": float(max_cheb_err),
        "lower_cert": lo_cert,
        "upper_cert": hi_cert,
    }


def audit_all_sos_certificates_decimal(payload):
    """Independently walk a serialized JSON payload and audit every continuous SOS certificate
    in exact 60-digit Decimal + global [0, infinity) interval/tail arithmetic:
      - origin check: sgn * (poly_coeffs_u[0] - k(0)) > 0 in exact Decimal
      - leading tail coefficient sign: sgn * c_top > 0 (or constant poly)
      - Gram PSD: min_gram_eig >= 0.0
      - global certified margin > 0.0 and mesh_min_margin > 0.0
      - exported bound equals certified_dual_obj with zero inward rounding discrepancy
    """
    total = 0
    origin_fails = []
    tail_fails = []
    neg_gram_fails = []
    neg_margin_fails = []
    obj_mismatch_fails = []

    def _walk(node, path="$", cur_key=""):
        nonlocal total
        if isinstance(node, dict):
            # Case 1: Standard solve_continuous_sos_sk dict (`lower_cert` + `upper_cert`)
            if "lower_cert" in node and "upper_cert" in node and "kernel" in node and "t" in node:
                kern = node["kernel"]
                tv = float(node["t"])
                u_mx = float(node.get("u_max", 64.0))
                mb = node.get("moment_bounds")
                for side_name, ck_key, val_key in (
                    ("lower", "lower_cert", "lower"),
                    ("upper", "upper_cert", "upper"),
                ):
                    cert = node[ck_key]
                    total += 1
                    ver = _verify_global_sos_poly(cert["poly_coeffs_u"], kern, tv, u_mx, side_name)
                    label = f"{path}.{ck_key}"
                    if not (ver["origin_margin_dec"] > 0):
                        origin_fails.append(f"{label}: origin={ver['origin_margin_dec']}")
                    if not ver["tail_leading_sign_ok"]:
                        tail_fails.append(f"{label}: coeffs={cert['poly_coeffs_u']}")
                    if float(cert["min_gram_eig"]) < 0.0:
                        neg_gram_fails.append(f"{label}: min_gram_eig={cert['min_gram_eig']}")
                    if (
                        ver["global_certified_margin"] <= 0.0
                        or float(cert["global_certified_margin"]) <= 0.0
                        or ver["mesh_min_margin"] <= 0.0
                        or float(cert["mesh_min_margin"]) <= 0.0
                    ):
                        neg_margin_fails.append(
                            f"{label}: global={ver['global_certified_margin']}, mesh={ver['mesh_min_margin']}"
                        )
                    if mb is None or len(mb) != len(cert["poly_coeffs_u"]):
                        obj_mismatch_fails.append(f"{label}: missing/invalid moment_bounds")
                    else:
                        re_obj = _eval_certified_dual_obj_decimal(cert["poly_coeffs_u"], mb, side_name)
                        if (
                            abs(float(node[val_key]) - float(cert["certified_dual_obj"])) > 0.0
                            or abs(float(node[val_key]) - re_obj) > 0.0
                        ):
                            obj_mismatch_fails.append(
                                f"{label}: val={node[val_key]}, cert={cert['certified_dual_obj']}, recomputed={re_obj}"
                            )
                return
            # Case 2: Tier 1 bench format (`M2_lower_cert`, `M2_upper_cert`, `M3_lower_cert`, `M3_upper_cert`)
            if "M2_lower_cert" in node and "M3_upper_cert" in node and cur_key.startswith("t="):
                tv = float(cur_key.split("=")[1])
                for pref in ("M2", "M3"):
                    mb = node.get(f"{pref}_moment_bounds")
                    for side_name in ("lower", "upper"):
                        ck_key = f"{pref}_{side_name}_cert"
                        val_key = f"{pref}_{side_name}"
                        cert = node[ck_key]
                        total += 1
                        ver = _verify_global_sos_poly(cert["poly_coeffs_u"], "C", tv, 64.0, side_name)
                        label = f"{path}.{ck_key}"
                        if not (ver["origin_margin_dec"] > 0):
                            origin_fails.append(f"{label}: origin={ver['origin_margin_dec']}")
                        if not ver["tail_leading_sign_ok"]:
                            tail_fails.append(f"{label}: coeffs={cert['poly_coeffs_u']}")
                        if float(cert["min_gram_eig"]) < 0.0:
                            neg_gram_fails.append(f"{label}: min_gram_eig={cert['min_gram_eig']}")
                        if (
                            ver["global_certified_margin"] <= 0.0
                            or float(cert["global_certified_margin"]) <= 0.0
                            or ver["mesh_min_margin"] <= 0.0
                            or float(cert["mesh_min_margin"]) <= 0.0
                        ):
                            neg_margin_fails.append(
                                f"{label}: global={ver['global_certified_margin']}, mesh={ver['mesh_min_margin']}"
                            )
                        if mb is None or len(mb) != len(cert["poly_coeffs_u"]):
                            obj_mismatch_fails.append(f"{label}: missing/invalid {pref}_moment_bounds")
                        else:
                            re_obj = _eval_certified_dual_obj_decimal(cert["poly_coeffs_u"], mb, side_name)
                            if (
                                abs(float(node[val_key]) - float(cert["certified_dual_obj"])) > 0.0
                                or abs(float(node[val_key]) - re_obj) > 0.0
                            ):
                                obj_mismatch_fails.append(
                                    f"{label}: val={node[val_key]}, cert={cert['certified_dual_obj']}, recomputed={re_obj}"
                                )
                return
            for k, v in node.items():
                _walk(v, f"{path}.{k}", k)
        elif isinstance(node, list):
            for idx, item in enumerate(node):
                _walk(item, f"{path}[{idx}]", "")

    _walk(payload)
    passed = (
        total == 90
        and len(origin_fails) == 0
        and len(tail_fails) == 0
        and len(neg_gram_fails) == 0
        and len(neg_margin_fails) == 0
        and len(obj_mismatch_fails) == 0
    )
    return {
        "total_certificates_audited": total,
        "origin_fails": origin_fails,
        "tail_fails": tail_fails,
        "neg_gram_fails": neg_gram_fails,
        "neg_margin_fails": neg_margin_fails,
        "obj_mismatch_fails": obj_mismatch_fails,
        "passed": passed,
    }


def _kernel_taylor_and_rem_exact_frac(kernel, t_frac, u_hi, deg):
    """Exact rational Maclaurin polynomial T_deg(u) in u and certified Leibniz alternating
    remainder bound R_deg(u_hi) >= sup_{u in [0, u_hi]} |k(u) - T_deg(u)|.
    """
    t2 = t_frac * t_frac
    z_max = t2 * u_hi
    if kernel == "C":
        if not (z_max < (2 * deg + 1) * (2 * deg + 2)):
            raise ValueError(f"Taylor degree {deg} insufficient for C kernel at z_max={float(z_max)}")
        coeffs = [((-1) ** j) * (t2 ** j) / math.factorial(2 * j) for j in range(deg + 1)]
        rem = (z_max ** (deg + 1)) / math.factorial(2 * deg + 2)
        return coeffs, rem
    if kernel == "GR":
        if not (z_max < (2 * deg + 2) * (2 * deg + 3)):
            raise ValueError(f"Taylor degree {deg} insufficient for GR kernel at z_max={float(z_max)}")
        coeffs = [((-1) ** j) * t_frac * (t2 ** j) / math.factorial(2 * j + 1) for j in range(deg + 1)]
        rem = t_frac * (z_max ** (deg + 1)) / math.factorial(2 * deg + 3)
        return coeffs, rem
    if kernel == "W":
        if not (z_max < (2 * deg + 3) * (2 * deg + 4)):
            raise ValueError(f"Taylor degree {deg} insufficient for W kernel at z_max={float(z_max)}")
        coeffs = [((-1) ** j) * 2 * t2 * (t2 ** j) / math.factorial(2 * j + 2) for j in range(deg + 1)]
        rem = 2 * t2 * (z_max ** (deg + 1)) / math.factorial(2 * deg + 4)
        return coeffs, rem
    raise ValueError(f"Unknown SK kernel: {kernel!r}")


def _monomial_to_bernstein_int_on_0_ucut(poly_u, u_cut):
    """Convert exact rational polynomial sum_{j=0}^D poly_u[j] u^j on [0, u_cut] into
    exact integer-scaled Bernstein coefficients (B_int, Q) with B_i = B_int[i] / Q.
    """
    D = len(poly_u) - 1
    u_pow = Fraction(1, 1)
    q_s = [Fraction(0, 1)] * (D + 1)
    for r in range(D + 1):
        if r > 0:
            u_pow *= u_cut
        q_s[r] = (poly_u[r] * u_pow) / math.comb(D, r)
    Q = 1
    for val in q_s:
        Q = math.lcm(Q, val.denominator)
    q_int = [val.numerator * (Q // val.denominator) for val in q_s]
    B_int = [0] * (D + 1)
    for i in range(D + 1):
        acc = 0
        for r in range(i + 1):
            acc += q_int[r] * math.comb(i, r)
        B_int[i] = acc
    return B_int, Q


def _bisect_bernstein_positive_int(B_int, Q, max_depth=16):
    """Certify strict positivity on [0, 1] via exact integer de Casteljau bisection.

    Returns `(ok, total_leaves, max_depth_used, min_certified_lb_frac)`.
    """
    D = len(B_int) - 1
    stack = [(B_int, Q, 0)]
    total_leaves = 0
    max_d = 0
    min_lb = None
    while stack:
        bi, qi, depth = stack.pop()
        m_val = min(bi)
        if m_val > 0:
            total_leaves += 1
            if depth > max_d:
                max_d = depth
            lb = Fraction(m_val, qi)
            if min_lb is None or lb < min_lb:
                min_lb = lb
            continue
        if depth >= max_depth:
            return (False, total_leaves, depth, Fraction(m_val, qi))
        w = list(bi)
        L = [0] * (D + 1)
        R = [0] * (D + 1)
        L[0] = w[0] << D
        R[D] = w[D] << D
        for r in range(1, D + 1):
            for i in range(D - r + 1):
                w[i] = w[i] + w[i + 1]
            sh = D - r
            L[r] = w[0] << sh
            R[D - r] = w[D - r] << sh
        q_next = qi << D
        # Exact power-of-2 common factor stripping to keep integer bit lengths compact
        g_all = q_next
        for x in L:
            g_all |= (x if x >= 0 else -x)
        for x in R:
            g_all |= (x if x >= 0 else -x)
        if g_all > 0:
            tz = (g_all & -g_all).bit_length() - 1
            if tz > 0:
                L = [x >> tz for x in L]
                R = [x >> tz for x in R]
                q_next >>= tz
        stack.append((R, q_next, depth + 1))
        stack.append((L, q_next, depth + 1))
    return (True, total_leaves, max_d, min_lb)


def _exact_rational_tail_check(c_frac, kernel, t_frac, u_cut_frac, sgn):
    """Shift g_tail(v) = sgn * (P(u_cut + v) - f_tail_bound) to v = u - u_cut >= 0 in exact
    Fraction arithmetic and certify q[0] > 0 and q[r] >= 0 for all r = 1..M.
    """
    if kernel == "C":
        f_bnd = Fraction(1, 1) if sgn > 0 else Fraction(-1, 1)
    elif kernel == "GR":
        u_int = int(u_cut_frac)
        isq = math.isqrt(u_int)
        if u_cut_frac == u_int and isq * isq == u_int:
            inv_sq = Fraction(1, isq)
        else:
            scale = 10 ** 20
            sq_floor = math.isqrt((u_cut_frac.numerator * (scale * scale)) // u_cut_frac.denominator)
            inv_sq = Fraction(scale, sq_floor)
        bnd = t_frac if t_frac <= inv_sq else inv_sq
        f_bnd = bnd if sgn > 0 else -bnd
    elif kernel == "W":
        t2 = t_frac * t_frac
        hi_w = Fraction(4, 1) / u_cut_frac
        f_bnd = (t2 if t2 <= hi_w else hi_w) if sgn > 0 else Fraction(0, 1)
    else:
        raise ValueError(f"Unknown SK kernel: {kernel!r}")

    M = len(c_frac) - 1
    q = [Fraction(0, 1)] * (M + 1)
    for k in range(M + 1):
        ck = c_frac[k]
        if ck == 0:
            continue
        for r in range(k + 1):
            q[r] += sgn * math.comb(k, r) * ck * (u_cut_frac ** (k - r))
    q[0] -= sgn * f_bnd
    ok = (q[0] > 0) and all(qr >= 0 for qr in q[1:])
    return ok, q[0], q


def audit_all_sos_coefficients_bernstein_rational(results_dict, taylor_deg=48, max_depth=16):
    """Coefficient-only exact rational (`fractions.Fraction`) Bernstein + alternating Taylor
    SOS verifier across ALL 90 serialized continuous SOS certificates on [0, infinity).

    Reads ONLY serialized polynomial coefficients (`poly_coeffs_u`), `kernel`, `t`, `u_max`,
    `moment_bounds`, and `lower`/`upper`/`certified_dual_obj` — ZERO reliance on unserialized
    Gram matrices (`min_gram_eig`, `sos_coeff_rel_err`, or solver-reported margins).
    """
    total = 0
    total_subintervals = 0
    max_depth_used = 0
    min_global_margin = None
    min_origin_margin = None
    min_tail_margin = None
    max_taylor_rem = Fraction(0, 1)

    origin_fails = []
    bernstein_fails = []
    tail_fails = []
    obj_binary64_fails = []
    obj_decimal_str_fails = []

    def _verify_one(label, coeffs, kern, tv, u_max_val, mb, side_name, exported_val, cert_obj_val):
        nonlocal total, total_subintervals, max_depth_used
        nonlocal min_global_margin, min_origin_margin, min_tail_margin, max_taylor_rem
        total += 1
        sgn = 1 if side_name == "upper" else -1
        t_frac = Fraction(str(float(tv)))
        c_frac = [Fraction(float(x)) for x in coeffs]
        M = len(c_frac) - 1

        # 1) Exact rational origin check at u = 0
        if kern == "C":
            k0_f = Fraction(1, 1)
        elif kern == "GR":
            k0_f = t_frac
        elif kern == "W":
            k0_f = t_frac * t_frac
        else:
            raise ValueError(f"Unknown SK kernel: {kern!r}")
        orig_m = sgn * (c_frac[0] - k0_f)
        if not (orig_m > 0):
            origin_fails.append(f"{label}: origin_margin={float(orig_m)}")
        if min_origin_margin is None or orig_m < min_origin_margin:
            min_origin_margin = orig_m

        # 2) Exact rational tail positivity on [U_cut, infinity)
        u_cut_int = int(round(float(u_max_val)))
        u_candidates = [u_cut_int]
        u_next = max(u_cut_int, 256)
        while u_next <= 4096:
            if u_next not in u_candidates:
                u_candidates.append(u_next)
            u_next *= 2
        tail_ok = False
        tail_lb = None
        u_cut_used = Fraction(u_cut_int, 1)
        for uc_i in u_candidates:
            uc_f = Fraction(uc_i, 1)
            ok_t, lb_t, _ = _exact_rational_tail_check(c_frac, kern, t_frac, uc_f, sgn)
            if ok_t:
                tail_ok = True
                tail_lb = lb_t
                u_cut_used = uc_f
                break
        if not tail_ok:
            tail_fails.append(f"{label}: tail shift non-positive up to u_cut=4096")
            return
        if min_tail_margin is None or tail_lb < min_tail_margin:
            min_tail_margin = tail_lb

        # 3) Exact rational degree-48 alternating Taylor + Bernstein subdivision on [0, U_cut]
        t_coeffs, rem_f = _kernel_taylor_and_rem_exact_frac(kern, t_frac, u_cut_used, int(taylor_deg))
        if rem_f > max_taylor_rem:
            max_taylor_rem = rem_f
        deg = max(int(taylor_deg), M)
        diff_u = [Fraction(0, 1)] * (deg + 1)
        for j in range(len(t_coeffs)):
            diff_u[j] = -sgn * t_coeffs[j]
        for j in range(M + 1):
            diff_u[j] += sgn * c_frac[j]
        diff_u[0] -= rem_f

        B_int, Q = _monomial_to_bernstein_int_on_0_ucut(diff_u, u_cut_used)
        ok_b, leaves, dep_used, b_lb = _bisect_bernstein_positive_int(B_int, Q, max_depth=int(max_depth))
        total_subintervals += leaves
        if dep_used > max_depth_used:
            max_depth_used = dep_used
        if not ok_b:
            bernstein_fails.append(f"{label}: depth={dep_used}, min_B={float(b_lb)}")
            return
        cert_m = min(orig_m, b_lb, tail_lb)
        if min_global_margin is None or cert_m < min_global_margin:
            min_global_margin = cert_m

        # 4) Exact rational dual objective check on serialized moment_bounds
        #    verified under BOTH exact binary64 Fraction(float) AND decimal-string Fraction(str(float))
        if mb is None or len(mb) != len(coeffs):
            obj_binary64_fails.append(f"{label}: missing/invalid moment_bounds")
            obj_decimal_str_fails.append(f"{label}: missing/invalid moment_bounds")
            return
        if float(exported_val) != float(cert_obj_val):
            obj_binary64_fails.append(f"{label}: exported={exported_val} != cert_obj={cert_obj_val}")
            obj_decimal_str_fails.append(f"{label}: exported={exported_val} != cert_obj={cert_obj_val}")

        dual_bin = Fraction(0, 1)
        dual_str = Fraction(0, 1)
        for ck_f, (lo_f, hi_f) in zip(coeffs, mb):
            cf_b = Fraction(float(ck_f))
            lo_b = Fraction(float(lo_f))
            hi_b = Fraction(float(hi_f))
            cf_s = Fraction(str(float(ck_f)))
            lo_s = Fraction(str(float(lo_f)))
            hi_s = Fraction(str(float(hi_f)))
            if side_name == "lower":
                dual_bin += cf_b * (lo_b if cf_b >= 0 else hi_b)
                dual_str += cf_s * (lo_s if cf_s >= 0 else hi_s)
            else:
                dual_bin += cf_b * (hi_b if cf_b >= 0 else lo_b)
                dual_str += cf_s * (hi_s if cf_s >= 0 else lo_s)

        val_bin = Fraction(float(exported_val))
        val_str = Fraction(str(float(exported_val)))
        if side_name == "lower":
            if val_bin > dual_bin:
                obj_binary64_fails.append(f"{label}: inward bin64 by {float(val_bin - dual_bin):.3e}")
            if val_str > dual_str:
                obj_decimal_str_fails.append(f"{label}: inward decstr by {float(val_str - dual_str):.3e}")
        else:
            if val_bin < dual_bin:
                obj_binary64_fails.append(f"{label}: inward bin64 by {float(dual_bin - val_bin):.3e}")
            if val_str < dual_str:
                obj_decimal_str_fails.append(f"{label}: inward decstr by {float(dual_str - val_str):.3e}")

    def _walk(node, path="$", cur_key=""):
        if isinstance(node, dict):
            if "lower_cert" in node and "upper_cert" in node and "kernel" in node and "t" in node:
                kern = node["kernel"]
                tv = float(node["t"])
                u_mx = float(node.get("u_max", 64.0))
                mb = node.get("moment_bounds")
                for side_name, ck_key, val_key in (
                    ("lower", "lower_cert", "lower"),
                    ("upper", "upper_cert", "upper"),
                ):
                    cert = node[ck_key]
                    _verify_one(
                        f"{path}.{ck_key}",
                        cert["poly_coeffs_u"],
                        kern,
                        tv,
                        u_mx,
                        mb,
                        side_name,
                        node[val_key],
                        cert["certified_dual_obj"],
                    )
                return
            if "M2_lower_cert" in node and "M3_upper_cert" in node and cur_key.startswith("t="):
                tv = float(cur_key.split("=")[1])
                for pref in ("M2", "M3"):
                    mb = node.get(f"{pref}_moment_bounds")
                    for side_name in ("lower", "upper"):
                        ck_key = f"{pref}_{side_name}_cert"
                        val_key = f"{pref}_{side_name}"
                        cert = node[ck_key]
                        _verify_one(
                            f"{path}.{ck_key}",
                            cert["poly_coeffs_u"],
                            "C",
                            tv,
                            64.0,
                            mb,
                            side_name,
                            node[val_key],
                            cert["certified_dual_obj"],
                        )
                return
            for k, v in node.items():
                _walk(v, f"{path}.{k}", k)
        elif isinstance(node, list):
            for idx, item in enumerate(node):
                _walk(item, f"{path}[{idx}]", "")

    _walk(results_dict)
    passed = (
        total == 90
        and len(origin_fails) == 0
        and len(bernstein_fails) == 0
        and len(tail_fails) == 0
        and len(obj_binary64_fails) == 0
        and len(obj_decimal_str_fails) == 0
        and (min_global_margin is not None and min_global_margin > 0)
    )
    return {
        "total_certificates_audited": total,
        "taylor_degree": int(taylor_deg),
        "max_bisection_depth_limit": int(max_depth),
        "total_bernstein_subintervals": int(total_subintervals),
        "max_bisection_depth_used": int(max_depth_used),
        "min_certified_global_margin": 0.0 if min_global_margin is None else float(min_global_margin),
        "min_certified_origin_margin": 0.0 if min_origin_margin is None else float(min_origin_margin),
        "min_certified_tail_margin": 0.0 if min_tail_margin is None else float(min_tail_margin),
        "max_taylor_remainder": float(max_taylor_rem),
        "origin_fails": origin_fails,
        "bernstein_fails": bernstein_fails,
        "tail_fails": tail_fails,
        "obj_binary64_fails": obj_binary64_fails,
        "obj_decimal_str_fails": obj_decimal_str_fails,
        "passed": passed,
    }


# ---------------------------------------------------------------------------
# Canonical JSON Hashing & Numeric Leaf Counting
# ---------------------------------------------------------------------------

VOLATILE_KEYS = ("runtime_sec", "total_runtime_sec", "module_runtimes_sec", "canonical_sha256")


def canonicalize_payload(obj, path="$"):
    """Recursively strip volatile fields and enforce strict string-only dict keys."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if not isinstance(k, str):
                raise TypeError(f"Non-string dict key {k!r} at {path}")
            if k in VOLATILE_KEYS:
                continue
            out[k] = canonicalize_payload(v, f"{path}.{k}")
        return out
    if isinstance(obj, (list, tuple)):
        return [canonicalize_payload(x, f"{path}[{i}]") for i, x in enumerate(obj)]
    return obj


def canonical_sha256(payload):
    """Compute canonical SHA-256 over deterministic UTF-8 JSON (strict RFC-8259)."""
    stripped = canonicalize_payload(payload)
    blob = json.dumps(
        stripped,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def count_numeric_leaves(obj):
    """Count int/float leaves (strictly excluding bool) in a JSON-compatible structure."""
    if isinstance(obj, bool):
        return 0
    if isinstance(obj, (int, float)):
        return 1
    if isinstance(obj, dict):
        return sum(count_numeric_leaves(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return sum(count_numeric_leaves(x) for x in obj)
    return 0
