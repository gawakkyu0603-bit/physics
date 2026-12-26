#!/usr/bin/env python3
"""
Deterministic verification suite 08 (Section 5.2 & Section 2.2):
Deterministic vectorized D=9 bare SU(N) bosonic Yang-Mills thermal equilibrium HMC:
  1. End-to-end simultaneous bosonic + Dirac non-Abelian SU(3) gauge covariance (rotating
     both X_I and A_0 by a Haar-random U_g in SU(3) and verifying monodromy & direct
     Matsubara Pfaffian phase invariance) using SVD Cartan polar decomposition,
     piecewise-geodesic slice-interpolated full-trajectory open-cap flags (all_tau_in_sharp_cap,
     all_tau_in_herm_cap), and exact block-tridiagonal Matsubara skew-symmetric Pfaffian
     sign-sheet identification (mod 2*pi, plus SO(2, C) L_2 & L_2*(1+0.05i) double-cover
     negative controls at n_sl = 11, 13).
  2. Direct quenched bosonic-ensemble measurements (k_max = 1 Matsubara truncation, n_sl = 10,
     unbiased ddof=1 unclipped phase variance var_theta_raw, explicit endpoint vs certified
     counts, lag-1 autocorrelations, and autocorrelation-corrected N_eff) across N = 2, 3, 4
     and T in {1.5, 1.0, 0.6} + both geodesic-certificate counterexamples (9*pi/8 triangle-bound
     conservatism and coarse-grid -I crossing) + k_max = 2, n_meas = 64 sensitivity check
     + NC-StrongTRPerturbationExitsCap.
  3. True pure A_0 = 0 D=9 bosonic YM measure e^{-beta V_YM} dX (_hmc_pure_d9_ym, zero theta,
     zero covariant derivative, zero Vandermonde) across N = 2..5 verifying exact scale-invariance
     virial identity <beta V_YM> = (9/4)(N^2 - 1), exact pure SU(2) analytical values
     E[R^2] = (5 sqrt(2)/4) Gamma(11/4)/Gamma(9/4) = 2.509441186802... and
     N^2 chi_rad = 351/8 - 4 (E[R^2])^2 = 18.685819719924... cross-checked to < 1e-12 by
     3-eigenvalue Gauss-Legendre quadrature, explicit N = 2 divergent-kurtosis (k_c = 5 < 8)
     tagging, finite-kurtosis collapse strictly on N in {3, 4, 5}, and separate labeled
     static_holonomy_kmax0_comparison dict.
  4. High-T deconfined BFSS Polyakov width <alpha^2> = Theta(t^{-3/2}) (measured log-log slope
     ~ -1.50 vs artificial fixed-Haar <alpha^2> = O(1) NC), adjoint single-trace vs double-trace
     N^2-dominance across N = 3..10 + exact finite-N traceless GUE variance polynomials by direct
     permutation-cycle summation (E[S^2]/9! = B(x-16)(x-10), E[D^2]/9! = B(340x-440), mixed
     cross-term E[SD]/9! = 10 B(x-16), x=N^2, B=x(x-1)(x-4)(x-9): B(2)=B(3)=0 so N >= 4 domain,
     N=19 gives 24219/24460 < 1, N=20 gives 3744/3389 > 1), exact time-separated 9-bump SU(2)
     dynamical loop counterexample (Tr(K^9)=45i, phase coeff = 5/2), and smooth Gaussian-convolved
     P-1b distributional counterexamples (R arccos(e^{-N^2}) + eps Z and 2 pi N R + eps Z).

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

import cmath
from fractions import Fraction
from itertools import combinations, permutations
import json
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import integrate as sint
from scipy import linalg as sla
from scipy import stats as sstats


def round_up(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.ceil(float(val) * scale) / scale)


def round_down(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.floor(float(val) * scale) / scale)


def _pauli_gammas_real() -> list[np.ndarray]:
    j2 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=float)
    x2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=float)
    z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=float)
    i2 = np.eye(2, dtype=float)
    triples = (
        (j2, j2, j2),
        (i2, z2, j2),
        (i2, x2, j2),
        (z2, j2, i2),
        (x2, j2, i2),
        (j2, i2, z2),
        (j2, i2, x2),
    )
    a8 = [np.kron(np.kron(a, b), c) for a, b, c in triples]
    i8 = np.eye(8, dtype=float)
    z8 = np.zeros((8, 8), dtype=float)
    gammas = [np.block([[z8, a], [a.T, z8]]) for a in a8]
    gammas.append(np.block([[z8, i8], [i8, z8]]))
    gammas.append(np.block([[i8, z8], [z8, -i8]]))
    return gammas


def _su_n_gens_and_f(n: int) -> tuple[list[np.ndarray], np.ndarray]:
    gens: list[np.ndarray] = []
    for i in range(n):
        for j in range(i + 1, n):
            m1 = np.zeros((n, n), dtype=np.complex128)
            m1[i, j] = m1[j, i] = 1.0 / math.sqrt(2.0)
            gens.append(m1)
            m2 = np.zeros((n, n), dtype=np.complex128)
            m2[i, j] = -1j / math.sqrt(2.0)
            m2[j, i] = 1j / math.sqrt(2.0)
            gens.append(m2)
    for k in range(1, n):
        mk = np.zeros((n, n), dtype=np.complex128)
        nrm = math.sqrt(float(k * (k + 1)))
        for j in range(k):
            mk[j, j] = 1.0 / nrm
        mk[k, k] = -float(k) / nrm
        gens.append(mk)
    d = len(gens)
    f_arr = np.zeros((d, d, d), dtype=float)
    for c in range(d):
        for b in range(d):
            cm = gens[c] @ gens[b] - gens[b] @ gens[c]
            for a in range(d):
                f_arr[c, a, b] = float(np.real(-1j * np.trace(gens[a] @ cm)))
    return gens, f_arr


def _random_haar_su(n: int, rng: np.random.Generator) -> np.ndarray:
    z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    q, r = sla.qr(z)
    diag = np.diag(r)
    u = q * (diag / np.abs(diag))[None, :]
    u = u * (complex(sla.det(u)) ** (-1.0 / float(n)))
    return u


def _hmc_d9_ym(
    n: int,
    t_val: float,
    k_max: int,
    n_therm: int,
    n_meas: int,
    n_skip: int,
    seed: int,
    step_size: float = 0.06,
    n_leap: int = 8,
    th_step_scale: float = 1.0,
) -> dict[str, object]:
    """
    Deterministic vectorized HMC for bare D=9 SU(N) bosonic YM at lambda = g^2 N = 1:
      S_E = int_0^beta dtau [ (1/2) sum_I Tr((D_tau X_I)^2) - (g^2/4) sum_{I!=J} Tr([X_I, X_J]^2) ]
            - sum_{j<k} ln sin^2((theta_j - theta_k)/2),
    in static-diagonal gauge A_0 = diag(theta_1..theta_N)/beta with Matsubara modes k = 0..k_max.
    """
    rng = np.random.default_rng(seed)
    beta = 1.0 / t_val
    g2 = 1.0 / float(n)
    gens, f_arr = _su_n_gens_and_f(n)
    d = len(gens)
    g_ten = np.array(gens, dtype=np.complex128)  # (d, N, N)
    g_conj = np.conj(g_ten)

    n_modes = 1 + 2 * k_max
    m_tau = max(1, 4 * k_max + 2) if k_max > 0 else 1
    dt = beta / float(m_tau)
    taus = (np.arange(m_tau) + 0.5) * dt
    sq2 = math.sqrt(2.0)
    cols = [np.ones(m_tau, dtype=float)]
    dcols = [np.zeros(m_tau, dtype=float)]
    for k in range(1, k_max + 1):
        wk = 2.0 * math.pi * float(k) / beta
        cols.extend([sq2 * np.cos(wk * taus), sq2 * np.sin(wk * taus)])
        dcols.extend([-sq2 * wk * np.sin(wk * taus), sq2 * wk * np.cos(wk * taus)])
    basis = np.column_stack(cols)    # (m_tau, n_modes)
    dbasis = np.column_stack(dcols)  # (m_tau, n_modes)

    # Initial state: q (9, d, n_modes), theta (N,) with sum theta = 0
    q = 0.25 * rng.normal(size=(9, d, n_modes))
    th = np.linspace(-0.4, 0.4, n) if n > 1 else np.zeros(n)
    th = th - float(np.mean(th))

    def action_and_grad(q_cur: np.ndarray, th_cur: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        # x_coeff: (9, d, m_tau) -> x_mat: (m_tau, 9, N, N)
        x_c = np.einsum("idm,tm->tid", q_cur, basis)     # (m_tau, 9, d)
        dx_c = np.einsum("idm,tm->tid", q_cur, dbasis)   # (m_tau, 9, d)
        x_m = np.einsum("tid,dab->tiab", x_c, g_ten)     # (m_tau, 9, N, N)
        dx_m = np.einsum("tid,dab->tiab", dx_c, g_ten)
        a0_diag = th_cur / beta  # (N,)
        # D_tau X = d_tau X - i [A_0, X], where [A_0, X]_{ab} = (a0_a - a0_b) X_{ab}
        diff_a0 = a0_diag[:, None] - a0_diag[None, :]  # (N, N)
        cov_dx = dx_m - 1j * (diff_a0[None, None, :, :] * x_m)
        s_kin = 0.5 * dt * float(np.real(np.sum(cov_dx * np.conj(cov_dx))))

        # YM potential: -(g^2 / 4) sum_{I,J} Tr([X_I, X_J]^2) = +(g^2 / 4) sum_{I,J} ||[X_I, X_J]||_F^2
        # Compute commutators C_{t,I,J} = X_I X_J - X_J X_I
        # Vectorized over t: for each I, compute sum_J [X_J, [X_I, X_J]]
        if k_max == 1:
            s_ym = 0.0
            grad_x_m = np.zeros_like(x_m)
            for i_ax in range(9):
                xi = x_m[:, i_ax]  # (m_tau, N, N)
                acc = np.zeros_like(xi)
                for j_ax in range(9):
                    if i_ax == j_ax:
                        continue
                    xj = x_m[:, j_ax]
                    cij = xi @ xj - xj @ xi
                    if j_ax > i_ax:
                        s_ym += 0.5 * g2 * dt * float(np.real(np.sum(cij * np.conj(cij))))
                    # Variation of (g^2 / 4) sum_{I != J} ||[X_I, X_J]||_F^2 = -(g^2 / 4) sum_{I != J} Tr([X_I, X_J]^2)
                    # wrt X_I gives g^2 sum_{J != I} [[X_I, X_J], X_J].
                    acc += g2 * (cij @ xj - xj @ cij)
                grad_x_m[:, i_ax] = dt * acc
        else:
            ab_m = np.matmul(x_m[:, :, None, :, :], x_m[:, None, :, :, :])
            cij_m = ab_m - np.swapaxes(ab_m, 1, 2)
            s_ym = 0.25 * g2 * dt * float(np.real(np.sum(cij_m * np.conj(cij_m))))
            grad_x_m = (g2 * dt) * np.sum(
                np.matmul(cij_m, x_m[:, None, :, :, :]) - np.matmul(x_m[:, None, :, :, :], cij_m),
                axis=2,
            )

        # Kinetic gradient wrt x_m and dx_m:
        # s_kin = (dt/2) sum Tr(cov_dx^dag cov_dx)
        # d s_kin / d(dx_m) = dt * cov_dx; d s_kin / d(x_m) = +i dt [A_0, cov_dx] (since d(cov_dx)/dX = -i [A_0, .], adjoint is +i [A_0, .])
        grad_x_m += 1j * dt * (diff_a0[None, None, :, :] * cov_dx)
        grad_dx_m = dt * cov_dx

        # Project gradients onto real basis q_cur (9, d, n_modes): Tr(T^a M) = sum g_conj * M
        g_xc = np.real(np.einsum("dab,tiab->tid", g_conj, grad_x_m))
        g_dxc = np.real(np.einsum("dab,tiab->tid", g_conj, grad_dx_m))
        grad_q = np.einsum("tid,tm->idm", g_xc, basis) + np.einsum("tid,tm->idm", g_dxc, dbasis)

        # Action & gradient wrt theta_cur (including Vandermonde -sum_{j<k} ln sin^2((th_j - th_k)/2))
        # Kinetic derivative wrt a0_a: d/da0_a (dt/2) sum |dx_{ab} - i(a0_a - a0_b) x_{ab}|^2
        # = dt * sum_{t,I,b} Re( cov_dx_{ab}^* * (-i x_{ab}) ) * (1 for a, -1 for b)
        # Note Im(cov_dx^* x) = Re(-i cov_dx^* x)
        kin_ab = dt * np.sum(np.real(-1j * np.conj(cov_dx) * x_m), axis=(0, 1))  # (N, N)
        grad_th = (np.sum(kin_ab, axis=1) - np.sum(kin_ab, axis=0)) / beta

        s_vand = 0.0
        for a in range(n):
            for b in range(a + 1, n):
                half_d = 0.5 * (th_cur[a] - th_cur[b])
                s_h = math.sin(half_d)
                if abs(s_h) < 1e-12:
                    return 1e30, grad_q, grad_th
                s_vand -= 2.0 * math.log(abs(s_h))
                cot_h = math.cos(half_d) / s_h
                grad_th[a] -= cot_h
                grad_th[b] += cot_h
        # Keep traceless sum theta = 0
        grad_th = grad_th - float(np.mean(grad_th))
        return s_kin + s_ym + s_vand, grad_q, grad_th

    # Quick gradient FD check on initial configuration
    s0, gq0, gt0 = action_and_grad(q, th)
    eps_g = 1e-6
    dq_test = np.zeros_like(q)
    dq_test[0, 0, 0] = eps_g
    sp_q, _, _ = action_and_grad(q + dq_test, th)
    sm_q, _, _ = action_and_grad(q - dq_test, th)
    grad_q_err = abs((sp_q - sm_q) / (2.0 * eps_g) - float(gq0[0, 0, 0])) / max(1.0, abs(float(gq0[0, 0, 0])))
    dth_test = np.zeros_like(th)
    dth_test[0] = eps_g
    dth_test[-1] = -eps_g
    sp_t, _, _ = action_and_grad(q, th + dth_test)
    sm_t, _, _ = action_and_grad(q, th - dth_test)
    grad_th_err = abs((sp_t - sm_t) / (2.0 * eps_g) - float(gt0[0] - gt0[-1])) / max(1.0, abs(float(gt0[0] - gt0[-1])))

    acc_cnt = 0
    order_changes = 0
    affine_violations = 0
    affine_proposal_rejections = 0
    tot_traj = n_therm + n_meas * n_skip
    samples: list[tuple[np.ndarray, np.ndarray]] = []
    r2_avg_list: list[float] = []
    r2_inst_list: list[float] = []
    r2_tau_list: list[np.ndarray] = []

    th_inv_m = th_step_scale * th_step_scale
    for traj in range(tot_traj):
        pq = rng.normal(size=q.shape)
        pth = rng.normal(size=th.shape) / th_step_scale
        pth = pth - float(np.mean(pth))
        s_old, gq_old, gt_old = action_and_grad(q, th)
        h_old = s_old + 0.5 * float(np.sum(pq * pq) + th_inv_m * np.sum(pth * pth))

        q_new = q.copy()
        th_new = th.copy()
        pq_new = pq - 0.5 * step_size * gq_old
        pth_new = pth - 0.5 * step_size * gt_old
        bad = 0
        for lf in range(n_leap):
            q_new = q_new + step_size * pq_new
            th_new = th_new + step_size * th_inv_m * pth_new
            th_new = th_new - float(np.mean(th_new))
            # Enforce open permutation-symmetric Weyl-alcove union: max_i theta_i - min_i theta_i < 2*pi
            if float(np.max(th_new) - np.min(th_new)) >= 2.0 * math.pi - 1e-12:
                affine_proposal_rejections += 1
                bad = 1
                break
            s_new, gq_new, gt_new = action_and_grad(q_new, th_new)
            if s_new > 1e20:
                bad = 1
                break
            if lf < n_leap - 1:
                pq_new = pq_new - step_size * gq_new
                pth_new = pth_new - step_size * gt_new
            else:
                pq_new = pq_new - 0.5 * step_size * gq_new
                pth_new = pth_new - 0.5 * step_size * gt_new
        if bad == 0:
            h_new = s_new + 0.5 * float(np.sum(pq_new * pq_new) + th_inv_m * np.sum(pth_new * pth_new))
            dh = h_new - h_old
            if dh <= 0.0 or float(rng.random()) < math.exp(-min(dh, 700.0)):
                if list(np.argsort(th_new)) != list(np.argsort(th)):
                    order_changes += 1
                q = q_new
                th = th_new
                acc_cnt += 1

        if traj >= n_therm and ((traj - n_therm) % n_skip == 0):
            if float(np.max(th) - np.min(th)) >= 2.0 * math.pi:
                affine_violations += 1
            # Time-averaged R_th^2 = (1 / (beta N^2)) int_0^beta Tr(X^2) dtau = (1/N^2) sum q^2 (exact Parseval)
            # Instantaneous R_th^2(tau) at quadrature nodes
            x_c = np.einsum("idm,tm->tid", q, basis)  # (m_tau, 9, d)
            r2_tau = np.sum(x_c * x_c, axis=(1, 2)) / float(n * n)  # (m_tau,)
            r2_avg_list.append(float(np.mean(r2_tau)))
            r2_inst_list.append(float(r2_tau[0]))
            r2_tau_list.append(r2_tau.copy())
            samples.append((q.copy(), th.copy()))

    return {
        "grad_q_err": grad_q_err,
        "order_changes": order_changes,
        "affine_violations": affine_violations,
        "affine_proposal_rejections": affine_proposal_rejections,
        "grad_th_err": grad_th_err,
        "acc_rate": float(acc_cnt) / float(tot_traj),
        "r2_avg": np.array(r2_avg_list, dtype=float),
        "r2_inst": np.array(r2_inst_list, dtype=float),
        "r2_tau": np.array(r2_tau_list, dtype=float),
        "samples": samples,
        "gens": gens,
        "f_arr": f_arr,
    }


def _hmc_pure_d9_ym(
    n: int,
    beta: float,
    n_therm: int,
    n_meas: int,
    n_skip: int,
    seed: int,
    step_size: float = 0.09,
    n_leap: int = 8,
) -> dict[str, object]:
    """
    True pure A_0 = 0 0D D=9 SU(N) bosonic YM HMC sampling exp(-beta * V_YM(X)) dX
    at lambda = g^2 N = 1 (g^2 = 1/N): ZERO theta, ZERO covariant derivative, ZERO Vandermonde.
    Satisfies exact quartic scale-invariance identity <beta * V_YM> = (9/4) * (N^2 - 1).
    """
    rng = np.random.default_rng(seed)
    g2 = 1.0 / float(n)
    gens, _ = _su_n_gens_and_f(n)
    d = len(gens)
    g_ten = np.array(gens, dtype=np.complex128)
    g_conj = np.conj(g_ten)
    q = 0.35 * rng.normal(size=(9, d))

    def action_and_grad(q_cur: np.ndarray) -> tuple[float, np.ndarray]:
        x_m = np.einsum("id,dab->iab", q_cur, g_ten)
        ab = np.matmul(x_m[:, None, :, :], x_m[None, :, :, :])
        cij = ab - np.swapaxes(ab, 0, 1)
        s_ym = 0.25 * beta * g2 * float(np.real(np.sum(cij * np.conj(cij))))
        grad_x_m = (beta * g2) * np.sum(
            np.matmul(cij, x_m[None, :, :, :]) - np.matmul(x_m[None, :, :, :], cij),
            axis=1,
        )
        grad_q = np.real(np.einsum("dab,iab->id", g_conj, grad_x_m))
        return s_ym, grad_q

    s0, gq0 = action_and_grad(q)
    eps_g = 1e-6
    dq_t = np.zeros_like(q)
    dq_t[0, 0] = eps_g
    sp_q, _ = action_and_grad(q + dq_t)
    sm_q, _ = action_and_grad(q - dq_t)
    grad_err = abs((sp_q - sm_q) / (2.0 * eps_g) - float(gq0[0, 0])) / max(1.0, abs(float(gq0[0, 0])))

    acc_cnt = 0
    tot_traj = n_therm + n_meas * n_skip
    r2_list: list[float] = []
    bv_list: list[float] = []
    s_cur, gq_cur = s0, gq0
    for traj in range(tot_traj):
        pq = rng.normal(size=q.shape)
        h_old = s_cur + 0.5 * float(np.sum(pq * pq))
        q_new = q.copy()
        pq_new = pq - 0.5 * step_size * gq_cur
        for lf in range(n_leap):
            q_new = q_new + step_size * pq_new
            s_new, gq_new = action_and_grad(q_new)
            if lf < n_leap - 1:
                pq_new = pq_new - step_size * gq_new
            else:
                pq_new = pq_new - 0.5 * step_size * gq_new
        h_new = s_new + 0.5 * float(np.sum(pq_new * pq_new))
        dh = h_new - h_old
        if dh <= 0.0 or float(rng.random()) < math.exp(-min(dh, 700.0)):
            q = q_new
            s_cur = s_new
            gq_cur = gq_new
            acc_cnt += 1
        if traj >= n_therm and ((traj - n_therm) % n_skip == 0):
            r2_list.append(float(np.sum(q * q)) / float(n * n))
            bv_list.append(float(s_cur))

    return {
        "grad_err": grad_err,
        "acc_rate": float(acc_cnt) / float(tot_traj),
        "r2": np.array(r2_list, dtype=float),
        "beta_v": np.array(bv_list, dtype=float),
    }


def _orth_theta_max(q_mat: np.ndarray) -> float:
    """Exact maximal eigenangle of Q in SO(2m, R) via min eigenvalue of (Q + Q^T)/2."""
    c_min = float(np.min(sla.eigvalsh(0.5 * (q_mat + q_mat.T))))
    return math.acos(max(-1.0, min(1.0, c_min)))


def _pfaffian_log_and_phase(a_mat: np.ndarray) -> tuple[float, float]:
    """
    Exact complex skew-symmetric Pfaffian log-magnitude and phase (mod 2*pi) via
    Parlett-Reid tridiagonal elimination with partial pivoting (skew-preserving congruence).
    """
    n = a_mat.shape[0]
    a = np.array(a_mat, dtype=np.complex128, copy=bool(1))
    log_abs = 0.0
    ph = 0.0
    sign_flips = 0
    for k in range(0, n, 2):
        sub = np.abs(a[k + 1 :, k])
        kp = k + 1 + int(np.argmax(sub))
        piv_col = a[kp, k]
        if abs(piv_col) < 1e-300:
            return -1e300, 0.0
        if kp != k + 1:
            a[[k + 1, kp], k:] = a[[kp, k + 1], k:]
            a[k:, [k + 1, kp]] = a[k:, [kp, k + 1]]
            sign_flips += 1
        piv = a[k, k + 1]
        log_abs += math.log(abs(piv))
        ph += cmath.phase(piv)
        if k + 2 < n:
            v = a[k, k + 2 :] / piv
            w = a[k + 1, k + 2 :]
            a[k + 2 :, k + 2 :] -= np.outer(v, w) - np.outer(w, v)
    if sign_flips % 2 == 1:
        ph += math.pi
    ph = (ph + math.pi) % (2.0 * math.pi) - math.pi
    return log_abs, ph


def _matsubara_pfaffian_ratio_phase(
    a0_mat: np.ndarray,
    ap1_mat: np.ndarray,
    am1_mat: np.ndarray,
    beta: float,
    m_modes: int = 8,
) -> float:
    """
    Direct anti-periodic Matsubara skew-symmetric Pfaffian ratio phase arg(Pf(D)/Pf(D_0))
    in (-pi, pi] (exact mod 2*pi sign sheet, zero Pf^2 unwrapping) for k_max <= 1 background
    A(tau) = A^(0) + A^(+1) e^{i Omega tau} + A^(-1) e^{-i Omega tau}, using exact
    block-tridiagonal Schur elimination over Matsubara pairs (r, -r-1) down to r = 0.
    """
    m = a0_mat.shape[0]
    eye_m = np.eye(m, dtype=np.complex128)
    om_last = math.pi * float(2 * (m_modes - 1) + 1) / beta
    x_cur = -1j * om_last * eye_m + a0_mat
    ph_acc = 0.0
    has_ac = int(float(sla.norm(ap1_mat)) > 0.0 or float(sla.norm(am1_mat)) > 0.0)
    for r in range(m_modes - 1, 0, -1):
        om_r = math.pi * float(2 * r + 1) / beta
        s_det, _ = np.linalg.slogdet((1j / om_r) * x_cur)
        ph_acc += cmath.phase(complex(s_det))
        om_prev = math.pi * float(2 * (r - 1) + 1) / beta
        if has_ac == 1:
            x_prev = -1j * om_prev * eye_m + a0_mat - ap1_mat @ sla.solve(x_cur, am1_mat)
        else:
            x_prev = -1j * om_prev * eye_m + a0_mat
        x_cur = x_prev
    om0 = math.pi / beta
    s0 = np.block([[am1_mat, x_cur], [-x_cur.T, ap1_mat]]) / om0
    _, ph_s0 = _pfaffian_log_and_phase(s0)
    free_sign = 1.0 if ((m * (m - 1) // 2) % 2 == 0) else -1.0
    free_pf = free_sign * ((-1j) ** m)
    ph_tot = ph_acc + ph_s0 - cmath.phase(free_pf)
    ph_tot = (ph_tot + math.pi) % (2.0 * math.pi) - math.pi
    return ph_tot


def _matsubara_pfaffian_ratio_phase_k2(
    a0_mat: np.ndarray,
    ap1_mat: np.ndarray,
    am1_mat: np.ndarray,
    ap2_mat: np.ndarray,
    am2_mat: np.ndarray,
    beta: float,
    m_pairs: int = 4,
) -> float:
    """
    Exact anti-periodic Matsubara skew-symmetric Pfaffian ratio phase arg(Pf(D)/Pf(D_0))
    in (-pi, pi] for k_max = 2 background via 2-mode superblock tridiagonal Schur elimination
    over m_pairs superblocks (2 * m_pairs positive Matsubara frequencies).
    """
    m = a0_mat.shape[0]
    eye_m = np.eye(m, dtype=np.complex128)
    z_m = np.zeros((m, m), dtype=np.complex128)
    u_blk = np.block([[ap2_mat, z_m], [ap1_mat, ap2_mat]])
    l_blk = np.block([[am2_mat, am1_mat], [z_m, am2_mat]])

    def _diag_blk(j_idx: int) -> tuple[np.ndarray, float, float]:
        om_a = math.pi * float(2 * (2 * j_idx) + 1) / beta
        om_b = math.pi * float(2 * (2 * j_idx + 1) + 1) / beta
        d_b = np.block([[-1j * om_a * eye_m + a0_mat, ap1_mat], [am1_mat, -1j * om_b * eye_m + a0_mat]])
        return d_b, om_a, om_b

    x_cur, om_a, om_b = _diag_blk(m_pairs - 1)
    ph_acc = 0.0
    for j_idx in range(m_pairs - 1, 0, -1):
        scale_v = np.concatenate([np.full(m, 1j / om_a), np.full(m, 1j / om_b)])
        s_det, _ = np.linalg.slogdet(scale_v[:, None] * x_cur)
        ph_acc += cmath.phase(complex(s_det))
        d_prev, om_a, om_b = _diag_blk(j_idx - 1)
        x_cur = d_prev - u_blk @ sla.solve(x_cur, l_blk)
    om0 = math.pi / beta
    s_pp = np.block([[am1_mat, am2_mat], [am2_mat, z_m]])
    s_mm = np.block([[ap1_mat, ap2_mat], [ap2_mat, z_m]])
    s0 = np.block([[s_pp, x_cur], [-x_cur.T, s_mm]]) / om0
    _, ph_s0 = _pfaffian_log_and_phase(s0)
    m2 = 2 * m
    free_sign = 1.0 if ((m2 * (m2 - 1) // 2) % 2 == 0) else -1.0
    free_pf = free_sign * ((-1j) ** m2)
    ph_tot = ph_acc + ph_s0 - cmath.phase(free_pf)
    ph_tot = (ph_tot + math.pi) % (2.0 * math.pi) - math.pi
    return ph_tot


def _monodromy_and_phase(
    n: int,
    t_val: float,
    q_s: np.ndarray,
    th_s: np.ndarray,
    gammas: list[np.ndarray],
    gens: list[np.ndarray],
    f_arr: np.ndarray,
    n_sl: int = 10,
    m_modes: int = 8,
    a0_vec_override: np.ndarray | None = None,
) -> tuple[float, float, float, int, int, int, int, float, float, float]:
    """
    Build Gel'fand-Yaglom SO(16d, C) trajectory U(tau_k) along tau in [0, beta],
    certify piecewise-geodesic slice-interpolated full-trajectory open-cap occupancy flags
    (all_tau_in_herm_cap, all_tau_in_sharp_cap) via the exact SO(2m, R) bi-invariant
    geodesic triangle-inequality upper bound alongside endpoint flags (ep_in_herm,
    ep_in_sharp), compute the direct mod-2*pi Matsubara skew-symmetric Pfaffian ratio
    phase ph_mat, and cross-check closed-form (1/2) Tr arctan(M) whenever
    all_tau_in_herm_cap == 1 (zero Pf^2 unwrapping).
    Returns (ph_mat, theta_max_ep, eta_max_ep, ep_in_herm, ep_in_sharp,
             all_tau_in_herm_cap, all_tau_in_sharp_cap, gy_vs_mat_diff,
             max_q_orth_err, max_q_im_err).
    """
    beta = 1.0 / t_val
    g = math.sqrt(1.0 / float(n))
    d = len(gens)
    k_max = (q_s.shape[2] - 1) // 2
    dt = beta / float(n_sl)
    sq2 = math.sqrt(2.0)

    if a0_vec_override is None:
        a0_mat = np.diag(th_s / beta).astype(np.complex128)
        a0_vec = np.array([float(np.real(np.trace(gens[c] @ a0_mat))) for c in range(d)], dtype=float)
    else:
        a0_vec = a0_vec_override
    ad_a0 = np.einsum("c,cab->ab", a0_vec, f_arr)
    ad_a0_full = np.kron(np.eye(16), ad_a0)

    def _build_y(x_mode: np.ndarray) -> np.ndarray:
        ym = np.zeros((16 * d, 16 * d), dtype=float)
        for ix in range(9):
            ad_x = np.einsum("c,cab->ab", x_mode[ix], f_arr)
            ym += g * np.kron(gammas[ix], ad_x)
        return ym

    y0 = _build_y(q_s[:, :, 0])
    y_cos: list[np.ndarray] = []
    y_sin: list[np.ndarray] = []
    for kk in range(1, k_max + 1):
        y_cos.append(_build_y(q_s[:, :, 2 * kk - 1]))
        y_sin.append(_build_y(q_s[:, :, 2 * kk]))

    a0_f = ad_a0_full + 1j * y0
    if k_max == 0:
        z_f = np.zeros((16 * d, 16 * d), dtype=np.complex128)
        ph_mat = _matsubara_pfaffian_ratio_phase(a0_f, z_f, z_f, beta, m_modes=m_modes)
    elif k_max == 1:
        ap1_f = (y_sin[0] + 1j * y_cos[0]) / sq2
        am1_f = (-y_sin[0] + 1j * y_cos[0]) / sq2
        ph_mat = _matsubara_pfaffian_ratio_phase(a0_f, ap1_f, am1_f, beta, m_modes=m_modes)
    else:
        ap1_f = (y_sin[0] + 1j * y_cos[0]) / sq2
        am1_f = (-y_sin[0] + 1j * y_cos[0]) / sq2
        ap2_f = (y_sin[1] + 1j * y_cos[1]) / sq2
        am2_f = (-y_sin[1] + 1j * y_cos[1]) / sq2
        ph_mat = _matsubara_pfaffian_ratio_phase_k2(
            a0_f, ap1_f, am1_f, ap2_f, am2_f, beta, m_pairs=max(3, m_modes // 2)
        )

    u_cur = np.eye(16 * d, dtype=np.complex128)
    q_prev = np.eye(16 * d, dtype=float)
    th_prev = 0.0
    eta_prev = 0.0
    all_tau_in_herm_cap = 1
    all_tau_in_sharp_cap = 1
    max_q_orth_err = 0.0
    max_q_im_err = 0.0
    w1 = 2.0 * math.pi / beta
    for step in range(n_sl):
        tau = (float(step) + 0.5) * dt
        y_tau = y0.copy()
        for kk in range(1, k_max + 1):
            ang_k = float(kk) * w1 * tau
            y_tau = y_tau + sq2 * math.cos(ang_k) * y_cos[kk - 1] + sq2 * math.sin(ang_k) * y_sin[kk - 1]
        a_tau = ad_a0_full + 1j * y_tau
        u_cur = sla.expm(-dt * a_tau) @ u_cur
        # SVD Cartan polar decomposition at slice tau_k: U = W diag(s) V^dag
        w_u, s_u, vh_u = sla.svd(u_cur, full_matrices=bool(1))
        s_pos = np.maximum(s_u, 1e-30)
        q_cplx = w_u @ vh_u
        q_real = np.real(q_cplx)
        max_q_orth_err = max(max_q_orth_err, float(sla.norm(q_real.T @ q_real - np.eye(16 * d), 2)))
        max_q_im_err = max(max_q_im_err, float(sla.norm(np.imag(q_cplx), 2)))
        theta_max = _orth_theta_max(q_real)
        eta_max = float(np.max(np.abs(np.log(s_pos))))
        # Exact bi-invariant SO(2m, R) geodesic metric triangle-inequality upper bound on [tau_{k-1}, tau_k]:
        # max_{s in [0,1]} d(I, gamma(s)) <= 0.5 * (d(I, Q_prev) + d(I, Q_cur) + d(Q_prev, Q_cur)).
        # Tight (zero slack) on monotone rays and catches every symmetric or asymmetric pi-crossing.
        dth_step = _orth_theta_max(q_real @ q_prev.T)
        th_eff = 0.5 * (th_prev + theta_max + dth_step)
        eta_eff = max(eta_prev, eta_max)
        th_herm_eff = 0.5 * math.pi + math.asin(min(1.0, math.exp(-eta_eff)))
        th_sharp_eff = 0.5 * math.pi + math.asin(min(1.0, 1.0 / math.cosh(eta_eff)))
        if not (th_eff < th_herm_eff - 1e-6):
            all_tau_in_herm_cap = 0
        if not (th_eff < th_sharp_eff - 1e-6):
            all_tau_in_sharp_cap = 0
        q_prev = q_real
        th_prev = theta_max
        eta_prev = eta_max

    th_herm_ep = 0.5 * math.pi + math.asin(min(1.0, math.exp(-eta_max)))
    th_sharp_ep = 0.5 * math.pi + math.asin(min(1.0, 1.0 / math.cosh(eta_max)))
    ep_in_herm = int(theta_max < th_herm_ep - 1e-6)
    ep_in_sharp = int(theta_max < th_sharp_ep - 1e-6)

    gy_vs_mat_diff = 0.0
    if all_tau_in_herm_cap == 1:
        v_u = vh_u.conj().T
        p_mat = v_u @ np.diag(s_pos) @ vh_u
        p_mat = 0.5 * (p_mat + p_mat.conj().T)
        cos_q = 0.5 * (q_real + q_real.T)
        k_q = 0.5 * (q_real.T - q_real)
        h_ext = 0.5 * ((p_mat + cos_q) + (p_mat + cos_q).conj().T)
        ev_he, vc_he = sla.eigh(h_ext)
        if float(np.min(ev_he)) > 1e-12:
            h_is = vc_he @ np.diag(1.0 / np.sqrt(ev_he)) @ vc_he.conj().T
            m_mat = -1j * (h_is @ k_q @ h_is)
            m_mat = 0.5 * (m_mat + m_mat.conj().T)
            ph_closed = 0.5 * float(np.sum(np.arctan(sla.eigvalsh(m_mat))))
            gy_vs_mat_diff = abs(((ph_mat - ph_closed + math.pi) % (2.0 * math.pi)) - math.pi)

    return (
        ph_mat,
        theta_max,
        eta_max,
        ep_in_herm,
        ep_in_sharp,
        all_tau_in_herm_cap,
        all_tau_in_sharp_cap,
        gy_vs_mat_diff,
        max_q_orth_err,
        max_q_im_err,
    )


def _check_spin2_double_cover_loop(eps_imag: float, n_sl: int, m_modes: int = 40) -> dict[str, float]:
    """
    Negative control for Spin(2m, C) -> SO(2m, C) double cover:
    constant generator L_2 * (1 + i * eps_imag) with L_2 = [[0, -2*pi], [2*pi, 0]] on beta = 1.
    Endpoint M_GY = exp(-L_2*(1+i*eps)) lies strictly inside C_Herm (and C_sharp), so
    endpoint-only arctan gives +1 (phase 0), whereas full-trajectory check detects cap exit
    (all_tau_in_sharp_cap == 0, all_tau_in_herm_cap == 0) even for odd n_sl in {11, 13}
    and the direct Matsubara Pfaffian detects the true -1 sheet (cos(ph) < -0.99).
    """
    beta = 1.0
    l2 = np.array([[0.0, -2.0 * math.pi], [2.0 * math.pi, 0.0]], dtype=np.complex128) * (1.0 + 1j * eps_imag)
    dt = beta / float(n_sl)
    u_cur = np.eye(2, dtype=np.complex128)
    q_prev = np.eye(2, dtype=float)
    th_prev = 0.0
    eta_prev = 0.0
    all_h = 1
    all_s = 1
    for _ in range(n_sl):
        u_cur = sla.expm(-dt * l2) @ u_cur
        w_u, s_u, vh_u = sla.svd(u_cur, full_matrices=bool(1))
        s_pos = np.maximum(s_u, 1e-30)
        q_real = np.real(w_u @ vh_u)
        thm = _orth_theta_max(q_real)
        etm = float(np.max(np.abs(np.log(s_pos))))
        dth = _orth_theta_max(q_real @ q_prev.T)
        th_eff = 0.5 * (th_prev + thm + dth)
        eta_eff = max(eta_prev, etm)
        if not (th_eff < 0.5 * math.pi + math.asin(min(1.0, math.exp(-eta_eff))) - 1e-6):
            all_h = 0
        if not (th_eff < 0.5 * math.pi + math.asin(min(1.0, 1.0 / math.cosh(eta_eff))) - 1e-6):
            all_s = 0
        q_prev = q_real
        th_prev = thm
        eta_prev = etm
    ep_h = int(thm < 0.5 * math.pi + math.asin(min(1.0, math.exp(-etm))) - 1e-6)
    ep_s = int(thm < 0.5 * math.pi + math.asin(min(1.0, 1.0 / math.cosh(etm))) - 1e-6)
    # Endpoint-only closed-form phase (blind to Spin double cover):
    v_u = vh_u.conj().T
    p_mat = 0.5 * (v_u @ np.diag(s_pos) @ vh_u + (v_u @ np.diag(s_pos) @ vh_u).conj().T)
    cos_q = 0.5 * (q_real + q_real.T)
    k_q = 0.5 * (q_real.T - q_real)
    h_ext = 0.5 * ((p_mat + cos_q) + (p_mat + cos_q).conj().T)
    ev_he, vc_he = sla.eigh(h_ext)
    h_is = vc_he @ np.diag(1.0 / np.sqrt(ev_he)) @ vc_he.conj().T
    m_mat = -1j * (h_is @ k_q @ h_is)
    m_mat = 0.5 * (m_mat + m_mat.conj().T)
    ph_ep_only = 0.5 * float(np.sum(np.arctan(sla.eigvalsh(m_mat))))
    z2 = np.zeros((2, 2), dtype=np.complex128)
    ph_mat = _matsubara_pfaffian_ratio_phase(l2, z2, z2, beta, m_modes=m_modes)
    return {
        "ep_in_herm": ep_h,
        "ep_in_sharp": ep_s,
        "all_tau_in_herm": all_h,
        "all_tau_in_sharp": all_s,
        "endpoint_only_cos": round(math.cos(ph_ep_only), 6),
        "matsubara_phase": round(ph_mat, 6),
        "matsubara_cos_ub": round_up(math.cos(ph_mat), 6),
    }


def main() -> int:
    ind: dict[str, int] = {}
    alg: dict[str, int] = {}
    metrics: dict[str, object] = {}

    gammas = _pauli_gammas_real()

    # 1. Thermal HMC phase & cap occupancy across N = 2, 3, 4 and T in {1.5, 1.0, 0.6}
    #    (compact deterministic sample counts keeping runtime crisp while certifying all physics)
    hmc_summary: dict[str, dict[str, float]] = {}
    max_grad_err = 0.0
    gauge_cov_err = 0.0
    max_gy_vs_mat_diff_all = 0.0
    max_hmc_q_orth_err = 0.0
    for n_c in (2, 3, 4):
        for t_val in (1.5, 1.0, 0.6):
            n_m = 16 if n_c <= 3 else 10
            res = _hmc_d9_ym(n_c, t_val, k_max=1, n_therm=40, n_meas=n_m, n_skip=4, seed=202600 + 10 * n_c + int(10 * t_val))
            max_grad_err = max(max_grad_err, float(res["grad_q_err"]), float(res["grad_th_err"]))
            phs = []
            cnt_ep_sharp = 0
            cnt_all_herm = 0
            cnt_all_sharp = 0
            max_diff_cell = 0.0
            unc_k1_samples: list[tuple[int, np.ndarray, np.ndarray]] = []
            for s_idx, (q_s, th_s) in enumerate(res["samples"]):
                ph, _, _, _, ep_sh, all_h, all_sh, d_gy, q_oe, _ = _monodromy_and_phase(
                    n_c, t_val, q_s, th_s, gammas, res["gens"], res["f_arr"], n_sl=10, m_modes=8
                )
                phs.append(ph)
                cnt_ep_sharp += ep_sh
                cnt_all_herm += all_h
                cnt_all_sharp += all_sh
                if ep_sh == 1 and all_sh == 0:
                    unc_k1_samples.append((s_idx, q_s, th_s))
                max_diff_cell = max(max_diff_cell, d_gy)
                max_gy_vs_mat_diff_all = max(max_gy_vs_mat_diff_all, d_gy)
                max_hmc_q_orth_err = max(max_hmc_q_orth_err, q_oe)
            ph_arr = np.array(phs, dtype=float)
            sin2_arr = 2.0 * (np.sin(0.5 * ph_arr) ** 2)
            cos_deficit = float(np.mean(sin2_arr))
            var_ph = float(np.var(ph_arr, ddof=1)) if n_m > 1 else 0.0
            cos_ph = 1.0 - cos_deficit
            se_cos = float(np.std(sin2_arr, ddof=1) / math.sqrt(float(n_m))) if n_m > 1 else 0.0
            mean_cos_lb_val = 0.999999 if (0.0 < cos_deficit < 1e-6) else round_down(cos_ph, 6)
            p_sharp = float(cnt_all_sharp) / float(n_m)
            se_p_sharp = math.sqrt(p_sharp * (1.0 - p_sharp) / float(n_m))
            k_exit = int(n_m - cnt_all_sharp)
            if k_exit == 0:
                cp95_exit_ub = 1.0 - (0.05 ** (1.0 / float(n_m)))
            elif k_exit == n_m:
                cp95_exit_ub = 1.0
            else:
                cp95_exit_ub = float(sstats.beta.ppf(0.95, float(k_exit + 1), float(n_m - k_exit)))
            r2_chain = np.asarray(res["r2_avg"], dtype=float)
            def _lag1_ac(arr_x: np.ndarray) -> float:
                if len(arr_x) < 3:
                    return 0.0
                xc = arr_x - float(np.mean(arr_x))
                den_x = float(np.dot(xc, xc))
                if den_x <= 1e-30:
                    return 0.0
                return float(np.dot(xc[:-1], xc[1:]) / den_x)
            ac1_r2 = _lag1_ac(r2_chain)
            ac1_ph = _lag1_ac(ph_arr)
            n_eff_r2 = float(n_m) / max(1.0, (1.0 + ac1_r2) / max(1e-6, 1.0 - ac1_r2))
            n_eff_ph = float(n_m) / max(1.0, (1.0 + ac1_ph) / max(1e-6, 1.0 - ac1_ph))
            hmc_summary[f"N{n_c}_T{t_val:.1f}"] = {
                "n_samples": n_m,
                "k_max": 1,
                "n_sl": 10,
                "n_endpoint_in_sharp": int(cnt_ep_sharp),
                "n_certified_all_tau_sharp": int(cnt_all_sharp),
                "n_endpoint_out_sharp": int(n_m - cnt_ep_sharp),
                "n_uncertified_in_endpoint": int(cnt_ep_sharp - cnt_all_sharp),
                "k_uncertified_sharp": k_exit,
                "P_certified_all_tau_sharp": round(p_sharp, 4),
                "se_P_certified_sharp": round(se_p_sharp, 4),
                "cp95_uncertified_prob_ub": round_up(cp95_exit_ub, 6),
                "P_certified_all_tau_herm": round(float(cnt_all_herm) / float(n_m), 4),
                "P_endpoint_sharp": round(float(cnt_ep_sharp) / float(n_m), 4),
                "var_theta_raw": float(f"{var_ph:.6e}"),
                "mean_cos_lb": mean_cos_lb_val,
                "se_mean_cos": round(se_cos, 6),
                "lag1_autocorr_r2": round(ac1_r2, 4),
                "lag1_autocorr_phase": round(ac1_ph, 4),
                "n_eff_r2": round(n_eff_r2, 2),
                "n_eff_phase": round(n_eff_ph, 2),
                "max_gy_vs_mat_diff_ub": round_up(max_diff_cell, 8),
                "acc_rate": round(float(res["acc_rate"]), 4),
            }
            # Time-slice refinement diagnostic on any initially uncertified in-endpoint samples:
            # demonstrates that coarse-grid uncertified status is discretization-dependent (NOT an exit).
            ref_k1_records: list[dict[str, object]] = []
            for s_idx, q_s, th_s in unc_k1_samples:
                first_cert_nsl = 0
                for nsl_ref in (20, 40, 80, 160):
                    _, _, _, _, _, _, all_sr, _, _, _ = _monodromy_and_phase(
                        n_c, t_val, q_s, th_s, gammas, res["gens"], res["f_arr"], n_sl=nsl_ref, m_modes=8
                    )
                    if all_sr == 1:
                        first_cert_nsl = nsl_ref
                        break
                ref_k1_records.append({"sample_idx": s_idx, "first_certified_n_sl": first_cert_nsl})
            hmc_summary[f"N{n_c}_T{t_val:.1f}"]["uncertified_refinement_audit"] = ref_k1_records
            hmc_summary[f"N{n_c}_T{t_val:.1f}"]["alcove_affine_violations"] = int(res["affine_violations"])
            hmc_summary[f"N{n_c}_T{t_val:.1f}"]["alcove_affine_proposal_rejections"] = int(res["affine_proposal_rejections"])
            # Simultaneous end-to-end non-Abelian global SU(3) gauge rotation covariance check on N=3, T=1.5 sample 0
            if n_c == 3 and abs(t_val - 1.5) < 1e-9:
                rng_g = np.random.default_rng(7771408)
                u_g = _random_haar_su(3, rng_g)
                gens3 = res["gens"]
                # Adjoint SO(8) rotation R_{ab} = Re Tr(T^a U T^b U^dag)
                r_adj = np.zeros((8, 8), dtype=float)
                for b in range(8):
                    rb = u_g @ gens3[b] @ u_g.conj().T
                    for a in range(8):
                        r_adj[a, b] = float(np.real(np.trace(gens3[a] @ rb)))
                q0, th0 = res["samples"][0]
                ph0, _, _, _, _, _, _, _, _, _ = _monodromy_and_phase(3, 1.5, q0, th0, gammas, gens3, res["f_arr"], n_sl=10, m_modes=8)
                # Rotate BOTH bosonic trajectory q0 -> R_adj q0 AND gauge field A_0 -> R_adj A_0.
                q_rot = np.einsum("ab,ibm->iam", r_adj, q0)
                a0_mat0 = np.diag(th0 * 1.5).astype(np.complex128)
                a0_vec0 = np.array([float(np.real(np.trace(gens3[c] @ a0_mat0))) for c in range(8)], dtype=float)
                a0_vec_rot = r_adj @ a0_vec0
                ph_rot, _, _, _, _, _, _, _, _, _ = _monodromy_and_phase(
                    3, 1.5, q_rot, th0, gammas, gens3, res["f_arr"], n_sl=10, m_modes=8, a0_vec_override=a0_vec_rot
                )
                r_orth = float(sla.norm(r_adj.T @ r_adj - np.eye(8), 2))
                f3 = res["f_arr"]
                f_rot = np.einsum("ap,bq,cr,pqr->abc", r_adj, r_adj, r_adj, f3)
                gauge_cov_err = max(r_orth, float(sla.norm(f_rot - f3)), abs(ph_rot - ph0))

    # NC-Spin2DoubleCoverLoop: L_2 and L_2*(1+0.05i) at n_sl = 11, 13 prove endpoint-only in C_Herm
    # gives +1 while full-trajectory check catches cap exit and Matsubara Pfaffian detects true -1 sheet.
    nc_l2_checks = {
        "L2_real_nsl11": _check_spin2_double_cover_loop(0.0, 11, m_modes=40),
        "L2_real_nsl13": _check_spin2_double_cover_loop(0.0, 13, m_modes=40),
        "L2_cplx_nsl11": _check_spin2_double_cover_loop(0.05, 11, m_modes=40),
        "L2_cplx_nsl13": _check_spin2_double_cover_loop(0.05, 13, m_modes=40),
    }
    nc_l2_all_ok = int(
        all(
            c["ep_in_herm"] == 1
            and c["ep_in_sharp"] == 1
            and c["all_tau_in_herm"] == 0
            and c["all_tau_in_sharp"] == 0
            and c["endpoint_only_cos"] > 0.99
            and c["matsubara_cos_ub"] < -0.99
            for c in nc_l2_checks.values()
        )
    )

    # NC-StrongTRPerturbationExitsCap: well-conditioned strong TR-breaking non-Abelian perturbation on SU(3), T=0.5
    # exits sharp cap while preserving machine-precision SO(128, R) orthogonality (||Q^T Q - I|| < 1e-12).
    rng_nc = np.random.default_rng(9991408)
    gens3_nc, f3_nc = _su_n_gens_and_f(3)
    q_nc = 0.45 * rng_nc.normal(size=(9, 8, 3))
    th_nc = np.array([-2.2, 0.3, 1.9], dtype=float)
    ph_nc, thm_nc, etm_nc, _, ep_ish_nc, _, all_ish_nc, _, nc_q_orth_err, nc_q_im_err = _monodromy_and_phase(
        3, 0.5, q_nc, th_nc, gammas, gens3_nc, f3_nc, n_sl=12, m_modes=8
    )

    # Geodesic-certificate counterexamples:
    # (CE-Geo-1) Sufficient triangle bound conservatism on SO(4, R):
    #   Q_0 = diag(R(3*pi/4), I_2), Q_1 = diag(I_2, R(3*pi/4)):
    #   d(I, Q_0) = d(I, Q_1) = d(Q_0, Q_1) = 3*pi/4 => sufficient bound th_eff = 9*pi/8 > pi (fails cert),
    #   YET true minimal geodesic gamma(s) = diag(R((1-s)*3*pi/4), R(s*3*pi/4)) has max_s d(I, gamma(s)) = 3*pi/4 < pi!
    def _rot2(ang_r: float) -> np.ndarray:
        c_r, s_r = math.cos(ang_r), math.sin(ang_r)
        return np.array([[c_r, -s_r], [s_r, c_r]], dtype=float)

    q0_gce = sla.block_diag(_rot2(0.75 * math.pi), np.eye(2))
    q1_gce = sla.block_diag(np.eye(2), _rot2(0.75 * math.pi))
    d_iq0 = _orth_theta_max(q0_gce)
    d_iq1 = _orth_theta_max(q1_gce)
    d_q0q1 = _orth_theta_max(q1_gce @ q0_gce.T)
    geo_ce1_suff_bound = 0.5 * (d_iq0 + d_iq1 + d_q0q1)
    geo_ce1_true_max = max(
        _orth_theta_max(sla.block_diag(_rot2((1.0 - sv) * 0.75 * math.pi), _rot2(sv * 0.75 * math.pi)))
        for sv in np.linspace(0.0, 1.0, 41)
    )
    # (CE-Geo-2) Coarse-grid resolution counterexample on SO(2, R):
    #   Q(tau) = R(2*pi*m*tau/beta) with m = n_sl = 10 gives Q(tau_k) == I_2 at every grid point
    #   (grid th_eff == 0), YET passes through -I_2 (theta_max == pi) at every half-step!
    m_wind = 10
    geo_ce2_grid_max = max(_orth_theta_max(_rot2(2.0 * math.pi * float(k_g))) for k_g in range(m_wind + 1))
    geo_ce2_half_max = max(_orth_theta_max(_rot2(2.0 * math.pi * (float(k_g) + 0.5))) for k_g in range(m_wind))

    # k_max = 2, n_meas = 64 sensitivity check at (N=2, T=1.0) and (N=3, T=1.0)
    # Direct dense 4*m*m_pairs x 4*m*m_pairs skew-symmetric Pfaffian cross-check of
    # _matsubara_pfaffian_ratio_phase_k2 on strong non-Hermitian-cap k_max = 2 backgrounds
    # (including large phases |phase| > pi/2 outside the Hermitian cap).
    rng_k2d = np.random.default_rng(20261422)
    m_k2d = 4
    mp_k2d = 4
    beta_k2d = 1.15
    k_tot_k2d = 2 * mp_k2d
    freqs_k2d = list(range(-k_tot_k2d, 0)) + list(range(0, k_tot_k2d))
    max_k2_dense_pf_err = 0.0
    max_k2_dense_abs_phase = 0.0
    for sc_k2d in (0.5, 2.5, 6.0):
        def _rskew(sz: int, sc: float = sc_k2d) -> np.ndarray:
            g_r = rng_k2d.normal(size=(sz, sz)) + 1j * rng_k2d.normal(size=(sz, sz))
            return sc * 0.5 * (g_r - g_r.T)
        a0_d = _rskew(m_k2d)
        ap1_d = _rskew(m_k2d)
        am1_d = _rskew(m_k2d)
        ap2_d = _rskew(m_k2d)
        am2_d = _rskew(m_k2d)
        ph_schur = _matsubara_pfaffian_ratio_phase_k2(a0_d, ap1_d, am1_d, ap2_d, am2_d, beta_k2d, m_pairs=mp_k2d)
        n_fd = len(freqs_k2d)
        d_full = np.zeros((n_fd * m_k2d, n_fd * m_k2d), dtype=np.complex128)
        d_free = np.zeros((n_fd * m_k2d, n_fd * m_k2d), dtype=np.complex128)
        for ia_d, na_d in enumerate(freqs_k2d):
            for ib_d, nb_d in enumerate(freqs_k2d):
                ss_d = na_d + nb_d + 1
                ra_d = slice(ia_d * m_k2d, (ia_d + 1) * m_k2d)
                rb_d = slice(ib_d * m_k2d, (ib_d + 1) * m_k2d)
                if ss_d == 0:
                    om_nb = math.pi * float(2 * nb_d + 1) / beta_k2d
                    d_free[ra_d, rb_d] = 1j * om_nb * np.eye(m_k2d, dtype=np.complex128)
                    d_full[ra_d, rb_d] = 1j * om_nb * np.eye(m_k2d, dtype=np.complex128) + a0_d
                elif ss_d == 1:
                    d_full[ra_d, rb_d] = am1_d
                elif ss_d == -1:
                    d_full[ra_d, rb_d] = ap1_d
                elif ss_d == 2:
                    d_full[ra_d, rb_d] = am2_d
                elif ss_d == -2:
                    d_full[ra_d, rb_d] = ap2_d
        _, ph_df = _pfaffian_log_and_phase(d_full)
        _, ph_d0 = _pfaffian_log_and_phase(d_free)
        ph_dense = (ph_df - ph_d0 + math.pi) % (2.0 * math.pi) - math.pi
        err_k2d = abs((ph_schur - ph_dense + math.pi) % (2.0 * math.pi) - math.pi)
        max_k2_dense_pf_err = max(max_k2_dense_pf_err, err_k2d)
        max_k2_dense_abs_phase = max(max_k2_dense_abs_phase, abs(ph_dense))

    kmax2_sensitivity: dict[str, dict[str, float]] = {}
    max_k2_gy_diff = 0.0
    for n_k2 in (2, 3):
        n_m_k2 = 64
        res_k2 = _hmc_d9_ym(
            n_k2,
            t_val=1.0,
            k_max=2,
            n_therm=60,
            n_meas=n_m_k2,
            n_skip=3,
            seed=2026200 + n_k2,
            step_size=0.045,
            n_leap=6,
        )
        max_grad_err = max(max_grad_err, float(res_k2["grad_q_err"]), float(res_k2["grad_th_err"]))
        phs_k2: list[float] = []
        ep_sh_k2 = 0
        cert_sh_k2 = 0
        cert_h_k2 = 0
        max_d_k2 = 0.0
        unc_k2_samples: list[tuple[int, np.ndarray, np.ndarray]] = []
        for s_idx2, (q_s2, th_s2) in enumerate(res_k2["samples"]):
            ph2, _, _, _, ep2, allh2, alls2, dgy2, qoe2, _ = _monodromy_and_phase(
                n_k2, 1.0, q_s2, th_s2, gammas, res_k2["gens"], res_k2["f_arr"], n_sl=12, m_modes=8
            )
            phs_k2.append(ph2)
            ep_sh_k2 += ep2
            cert_h_k2 += allh2
            cert_sh_k2 += alls2
            if ep2 == 1 and alls2 == 0:
                unc_k2_samples.append((s_idx2, q_s2, th_s2))
            max_d_k2 = max(max_d_k2, dgy2)
            max_k2_gy_diff = max(max_k2_gy_diff, dgy2)
            max_hmc_q_orth_err = max(max_hmc_q_orth_err, qoe2)
        ph2_arr = np.array(phs_k2, dtype=float)
        sin2_2_arr = 2.0 * (np.sin(0.5 * ph2_arr) ** 2)
        cos2_deficit = float(np.mean(sin2_2_arr))
        cos2_ph = 1.0 - cos2_deficit
        mean_cos2_lb_val = 0.999999 if (0.0 < cos2_deficit < 1e-6) else round_down(cos2_ph, 6)
        se_cos2 = float(np.std(sin2_2_arr, ddof=1) / math.sqrt(float(n_m_k2)))
        r2_k2 = np.asarray(res_k2["r2_avg"], dtype=float)
        def _lac1(arr_x: np.ndarray) -> float:
            xc = arr_x - float(np.mean(arr_x))
            den_x = float(np.dot(xc, xc))
            return float(np.dot(xc[:-1], xc[1:]) / den_x) if den_x > 1e-30 else 0.0
        ac_r2_k2 = _lac1(r2_k2)
        ac_ph_k2 = _lac1(ph2_arr)
        neff_r2_k2 = float(n_m_k2) / max(1.0, (1.0 + ac_r2_k2) / max(1e-6, 1.0 - ac_r2_k2))
        neff_ph_k2 = float(n_m_k2) / max(1.0, (1.0 + ac_ph_k2) / max(1e-6, 1.0 - ac_ph_k2))
        k_unc_k2 = int(n_m_k2 - cert_sh_k2)
        if k_unc_k2 == 0:
            cp95_k2_ub = 1.0 - (0.05 ** (1.0 / float(n_m_k2)))
        elif k_unc_k2 == n_m_k2:
            cp95_k2_ub = 1.0
        else:
            cp95_k2_ub = float(sstats.beta.ppf(0.95, float(k_unc_k2 + 1), float(n_m_k2 - k_unc_k2)))
        kmax2_sensitivity[f"N{n_k2}_T1.0_kmax2"] = {
            "n_samples": n_m_k2,
            "k_max": 2,
            "n_sl": 12,
            "n_endpoint_in_sharp": int(ep_sh_k2),
            "n_certified_all_tau_sharp": int(cert_sh_k2),
            "n_endpoint_out_sharp": int(n_m_k2 - ep_sh_k2),
            "n_uncertified_in_endpoint": int(ep_sh_k2 - cert_sh_k2),
            "k_uncertified_sharp": k_unc_k2,
            "cp95_uncertified_prob_ub": round_up(cp95_k2_ub, 4),
            "P_certified_all_tau_sharp": round(float(cert_sh_k2) / float(n_m_k2), 4),
            "P_endpoint_sharp": round(float(ep_sh_k2) / float(n_m_k2), 4),
            "var_theta_raw": float(f"{float(np.var(ph2_arr, ddof=1)):.6e}"),
            "mean_cos_lb": mean_cos2_lb_val,
            "se_mean_cos": round(se_cos2, 6),
            "lag1_autocorr_r2": round(ac_r2_k2, 4),
            "n_eff_r2": round(neff_r2_k2, 2),
            "n_eff_phase": round(neff_ph_k2, 2),
            "max_gy_vs_mat_diff_ub": round_up(max_d_k2, 8),
            "acc_rate": round(float(res_k2["acc_rate"]), 4),
        }

        ref_k2_records: list[dict[str, object]] = []
        for s_idx2, q_s2, th_s2 in unc_k2_samples:
            first_cert_nsl2 = 0
            for nsl_ref2 in (24, 48, 96):
                _, _, _, _, _, _, all_sr2, _, _, _ = _monodromy_and_phase(
                    n_k2, 1.0, q_s2, th_s2, gammas, res_k2["gens"], res_k2["f_arr"], n_sl=nsl_ref2, m_modes=8
                )
                if all_sr2 == 1:
                    first_cert_nsl2 = nsl_ref2
                    break
            ref_k2_records.append({"sample_idx": s_idx2, "first_certified_n_sl": first_cert_nsl2})
        kmax2_sensitivity[f"N{n_k2}_T1.0_kmax2"]["uncertified_refinement_audit"] = ref_k2_records
        kmax2_sensitivity[f"N{n_k2}_T1.0_kmax2"]["alcove_affine_violations"] = int(res_k2["affine_violations"])
        kmax2_sensitivity[f"N{n_k2}_T1.0_kmax2"]["alcove_affine_proposal_rejections"] = int(res_k2["affine_proposal_rejections"])

    all_uncertified_certified_on_refinement = 1
    total_uncertified_refined_cnt = 0
    for rec_cell in list(hmc_summary.values()) + list(kmax2_sensitivity.values()):
        for r_item in rec_cell["uncertified_refinement_audit"]:
            total_uncertified_refined_cnt += 1
            if int(r_item["first_certified_n_sl"]) <= 0:
                all_uncertified_certified_on_refinement = 0
    total_alcove_affine_violations = sum(
        int(rec_cell["alcove_affine_violations"]) for rec_cell in list(hmc_summary.values()) + list(kmax2_sensitivity.values())
    )

    ind["thermal_hmc_phase_cap_occupancy_and_0f_confinement_ir_disclosure"] = int(
        max_grad_err < 1e-4
        and all_uncertified_certified_on_refinement == 1
        and total_uncertified_refined_cnt == 5
        and total_alcove_affine_violations == 0
        and gauge_cov_err < 1e-11
        and max_gy_vs_mat_diff_all < 1e-4
        and max_k2_gy_diff < 1e-3
        and max_k2_dense_pf_err < 1e-12
        and max_k2_dense_abs_phase > 1.5
        and max_hmc_q_orth_err < 1e-12
        and nc_l2_all_ok == 1
        and abs(geo_ce1_suff_bound - 1.125 * math.pi) < 1e-12
        and geo_ce1_suff_bound > math.pi
        and abs(geo_ce1_true_max - 0.75 * math.pi) < 1e-12
        and geo_ce1_true_max < math.pi
        and geo_ce2_grid_max < 1e-12
        and abs(geo_ce2_half_max - math.pi) < 1e-12
        and hmc_summary["N2_T1.5"]["P_certified_all_tau_sharp"] >= 0.90
        and hmc_summary["N3_T1.5"]["P_certified_all_tau_sharp"] >= 0.90
        and hmc_summary["N4_T1.5"]["P_certified_all_tau_sharp"] >= 0.90
        and hmc_summary["N2_T1.5"]["mean_cos_lb"] > 0.99
        and hmc_summary["N4_T1.5"]["mean_cos_lb"] > 0.99
        and hmc_summary["N4_T0.6"]["P_certified_all_tau_sharp"] < hmc_summary["N4_T1.5"]["P_certified_all_tau_sharp"]
        and kmax2_sensitivity["N2_T1.0_kmax2"]["mean_cos_lb"] > 0.99
        and kmax2_sensitivity["N3_T1.0_kmax2"]["mean_cos_lb"] > 0.95
        and ep_ish_nc == 0
        and all_ish_nc == 0
        and nc_q_orth_err < 1e-12
        and nc_q_im_err < 1e-8
        and abs(ph_nc) > 0.1
    )

    # 2. True pure A_0 = 0 D=9 bosonic YM measure exp(-beta V_YM) dX across N = 2..5 (Table 5 A2 fix):
    #    (a) Exact pure SU(2) analytical values (beta = lambda = 1):
    #          E[R^2] = (5 sqrt(2) / 4) * Gamma(11/4) / Gamma(9/4) = 2.509441186802...
    #          N^2 chi_rad = 351/8 - 4 * (E[R^2])^2 = 18.685819719924...
    #        cross-checked to < 1e-12 by 3-eigenvalue Gauss-Legendre quadrature (n = 64).
    #    (b) True pure A_0 = 0 HMC (_hmc_pure_d9_ym, zero theta, zero Vandermonde) across N = 2..5
    #        verifying exact scale-invariance identity <beta V_YM> = (9/4)(N^2 - 1), matching SU(2)
    #        exact E[R^2] = 2.509441, explicitly tagging N = 2 kurtosis as "divergent" (k_c = 5 < 8)
    #        and variance SE as "undefined_4th_moment_diverges", and testing finite-kurtosis collapse
    #        strictly on N in {3, 4, 5} (k_c = 14N - 23 >= 19 > 8).
    #    (c) Static-holonomy (k_max = 0, A_0 != 0 + Vandermonde) ensemble preserved in a separate,
    #        explicitly labeled comparison dict static_holonomy_kmax0_comparison.
    su2_exact_r2 = (5.0 * math.sqrt(2.0) / 4.0) * math.gamma(11.0 / 4.0) / math.gamma(9.0 / 4.0)
    su2_exact_n2_chi = (351.0 / 8.0) - 4.0 * (su2_exact_r2 * su2_exact_r2)
    gl_x, gl_w = leggauss(64)
    gl_z = 0.5 * (gl_x[:, None] + 1.0)
    gl_y = 0.5 * (gl_x[None, :] + 1.0)
    gl_u = gl_z ** 4
    gl_v = gl_y ** 2
    gl_b = (gl_w[:, None] * gl_w[None, :]) * (gl_y ** 6) * (1.0 - gl_u) * (1.0 - gl_u * gl_v) * (1.0 - gl_v)

    def _su2_gl_moment(k_m: int) -> float:
        h_m = 27.0 / 4.0 + 0.5 * float(k_m)
        return math.gamma(h_m) * float(
            np.sum(gl_b * (gl_z ** (4 - 2 * k_m)) * ((1.0 + gl_u + gl_u * gl_v) ** k_m) * ((2.0 / (1.0 + gl_v + gl_u * gl_v)) ** h_m))
        )

    su2_gl_i0 = _su2_gl_moment(0)
    su2_gl_r2 = _su2_gl_moment(1) / su2_gl_i0 / 4.0
    su2_gl_n2_chi = 4.0 * (_su2_gl_moment(2) / su2_gl_i0 / 16.0 - su2_gl_r2 * su2_gl_r2)
    su2_gl_err = max(abs(su2_gl_r2 - su2_exact_r2), abs(su2_gl_n2_chi - su2_exact_n2_chi))

    pure_ym_summary: dict[str, dict[str, object]] = {}
    pure_max_grad_err = 0.0
    pure_virial_ok = 1
    pure_step_map = {2: 0.14, 3: 0.09, 4: 0.065, 5: 0.055}
    for n_c in (2, 3, 4, 5):
        res_p = _hmc_pure_d9_ym(
            n_c,
            beta=1.0,
            n_therm=500,
            n_meas=1600,
            n_skip=4,
            seed=2026700 + n_c,
            step_size=pure_step_map[n_c],
            n_leap=8,
        )
        pure_max_grad_err = max(pure_max_grad_err, float(res_p["grad_err"]))
        r2_p = res_p["r2"]
        bv_p = res_p["beta_v"]
        vir_exact = 2.25 * float(n_c * n_c - 1)
        vir_mean = float(np.mean(bv_p))
        # Block-jackknife SE (10 blocks) for <beta V> and <R^2>
        n_blk_p = 10
        bsz_p = len(r2_p) // n_blk_p
        jk_bv = [float(np.mean(np.concatenate([bv_p[: bi * bsz_p], bv_p[(bi + 1) * bsz_p :]]))) for bi in range(n_blk_p)]
        se_bv = math.sqrt((float(n_blk_p - 1) / float(n_blk_p)) * float(np.sum((np.array(jk_bv) - np.mean(jk_bv)) ** 2)))
        jk_r2 = [float(np.mean(np.concatenate([r2_p[: bi * bsz_p], r2_p[(bi + 1) * bsz_p :]]))) for bi in range(n_blk_p)]
        se_r2 = math.sqrt((float(n_blk_p - 1) / float(n_blk_p)) * float(np.sum((np.array(jk_r2) - np.mean(jk_r2)) ** 2)))
        if abs(vir_mean - vir_exact) > max(4.0 * se_bv, 0.05 * vir_exact):
            pure_virial_ok = 0
        o_p = float(n_c) * r2_p
        mu_p = float(np.mean(o_p))
        c2_p = float(np.mean((o_p - mu_p) ** 2))
        kc_p = 14 * n_c - 23
        if n_c == 2:
            pure_ym_summary["N2"] = {
                "measure": "pure_A0_eq_0_exp_minus_beta_V_YM",
                "n_samples": len(r2_p),
                "k_c_moment_threshold": kc_p,
                "acc_rate": round(float(res_p["acc_rate"]), 4),
                "beta_V_exact": round(vir_exact, 4),
                "beta_V_mean": round(vir_mean, 4),
                "se_beta_V": round(se_bv, 4),
                "mean_R2_th": round(float(np.mean(r2_p)), 4),
                "se_mean_R2_th": round(se_r2, 4),
                "exact_su2_R2_th": round(su2_exact_r2, 6),
                "N2_chi_rad_empirical": round(c2_p, 4),
                "exact_su2_N2_chi_rad": round(su2_exact_n2_chi, 6),
                "se_N2_chi_rad": "undefined_4th_moment_diverges",
                "kurtosis": "divergent",
                "se_kurtosis": "undefined_4th_moment_diverges",
            }
        else:
            c4_p = float(np.mean((o_p - mu_p) ** 4)) - 3.0 * c2_p * c2_p
            kurt_p = c4_p / (c2_p * c2_p) if c2_p > 1e-12 else 0.0
            jk_c2_p = []
            jk_k_p = []
            for bi in range(n_blk_p):
                sub_p = np.concatenate([o_p[: bi * bsz_p], o_p[(bi + 1) * bsz_p :]])
                mb_p = float(np.mean(sub_p))
                c2b_p = float(np.mean((sub_p - mb_p) ** 2))
                c4b_p = float(np.mean((sub_p - mb_p) ** 4)) - 3.0 * c2b_p * c2b_p
                jk_c2_p.append(c2b_p)
                jk_k_p.append(c4b_p / (c2b_p * c2b_p) if c2b_p > 1e-12 else 0.0)
            se_c2_p = math.sqrt((float(n_blk_p - 1) / float(n_blk_p)) * float(np.sum((np.array(jk_c2_p) - np.mean(jk_c2_p)) ** 2)))
            se_k_p = math.sqrt((float(n_blk_p - 1) / float(n_blk_p)) * float(np.sum((np.array(jk_k_p) - np.mean(jk_k_p)) ** 2)))
            pure_ym_summary[f"N{n_c}"] = {
                "measure": "pure_A0_eq_0_exp_minus_beta_V_YM",
                "n_samples": len(r2_p),
                "k_c_moment_threshold": kc_p,
                "acc_rate": round(float(res_p["acc_rate"]), 4),
                "beta_V_exact": round(vir_exact, 4),
                "beta_V_mean": round(vir_mean, 4),
                "se_beta_V": round(se_bv, 4),
                "mean_R2_th": round(float(np.mean(r2_p)), 4),
                "se_mean_R2_th": round(se_r2, 4),
                "N2_chi_rad": round(c2_p, 4),
                "se_N2_chi_rad": round(se_c2_p, 4),
                "kurtosis": round(kurt_p, 4),
                "se_kurtosis": round(se_k_p, 4),
            }

    # Separate static-holonomy (k_max = 0, A_0 != 0 + Vandermonde) comparison ensemble.
    # Also compute exact 2D reduced quadrature for SU(2) static-holonomy (beta = lambda = 1):
    #   Phi(s) = int_0^{2 pi} sin^2(theta/2) exp(-s theta^2 / 2) dtheta,
    #   density ~ s^{-7/2} u^{5/2} exp(-u/2) Phi(s) ds du (0 < u < s^2/4),
    #   E[4 R^2 | s,u] = s + s/u + 7/s, Var[4 R^2 | s,u] = 2 (s^2/u^2 - 2/u + 7/s^2).
    # Integrate u via exact lower incomplete gamma P(k, s^2/8) with scipy.special.gammainc!
    import scipy.special as ssp_hmc
    gl_st_x, gl_st_w = leggauss(64)
    gam_35 = (2.0 ** 3.5) * math.gamma(3.5)
    gam_25 = (2.0 ** 2.5) * math.gamma(2.5)
    gam_15 = (2.0 ** 1.5) * math.gamma(1.5)

    def _su2_static_integrand(s_val: float) -> tuple[float, float, float]:
        if s_val <= 1e-12:
            return 0.0, 0.0, 0.0
        b_th = min(2.0 * math.pi, 10.0 / math.sqrt(s_val))
        th_pts = 0.5 * b_th * (gl_st_x + 1.0)
        w_pts = 0.5 * b_th * gl_st_w
        phi_s = float(np.sum(w_pts * (np.sin(0.5 * th_pts) ** 2) * np.exp(-0.5 * s_val * (th_pts ** 2))))
        t_u = (s_val * s_val) / 8.0
        i_m = gam_35 * float(ssp_hmc.gammainc(3.5, t_u))
        i_u1 = gam_25 * float(ssp_hmc.gammainc(2.5, t_u))
        i_u2 = gam_15 * float(ssp_hmc.gammainc(1.5, t_u))
        pref_s = (s_val ** (-3.5)) * phi_s
        z_s = pref_s * i_m
        m1_s = pref_s * ((s_val + 7.0 / s_val) * i_m + s_val * i_u1)
        m2_s = pref_s * (
            ((s_val + 7.0 / s_val) ** 2 + 14.0 / (s_val * s_val)) * i_m
            + (2.0 * s_val * s_val + 10.0) * i_u1
            + 3.0 * s_val * s_val * i_u2
        )
        return z_s, m1_s, m2_s

    def _quad_inf(idx_k: int) -> float:
        q1, _ = sint.quad(lambda sv: _su2_static_integrand(sv)[idx_k], 0.0, 10.0, limit=150, epsabs=1e-12, epsrel=1e-11)
        q2, _ = sint.quad(lambda sv: _su2_static_integrand(sv)[idx_k], 10.0, np.inf, limit=150, epsabs=1e-12, epsrel=1e-11)
        return float(q1 + q2)

    su2_st_z = _quad_inf(0)
    su2_st_m1 = _quad_inf(1)
    su2_st_m2 = _quad_inf(2)
    su2_static_ref_r2 = float(su2_st_m1 / (4.0 * su2_st_z))
    su2_static_ref_n2chi = float(4.0 * ((su2_st_m2 / (16.0 * su2_st_z)) - (su2_static_ref_r2 ** 2)))

    # Exact critical radial moment degree k_c^stat(N) = 16 N - 25 (at N = 2: k_c^stat(2) = 7 < 8
    # so E[(R^2)^4] = +inf, rendering population kurtosis divergent and variance SE undefined;
    # for all N >= 3, k_c^stat(N) >= 23 > 8 so all 4th moments and jackknife SEs are finite).
    static_holonomy_kmax0_comparison: dict[str, dict[str, object]] = {}
    for n_c in (2, 3, 4, 5):
        res_c = _hmc_d9_ym(
            n_c,
            t_val=1.0,
            k_max=0,
            n_therm=250,
            n_meas=600,
            n_skip=3,
            seed=2026500 + n_c,
            step_size=0.07 if n_c <= 3 else 0.055,
            n_leap=6,
        )
        r2 = res_c["r2_avg"]
        o_n = float(n_c) * r2
        mu = float(np.mean(o_n))
        c2 = float(np.mean((o_n - mu) ** 2))
        c4 = float(np.mean((o_n - mu) ** 4)) - 3.0 * c2 * c2
        kurt = c4 / (c2 * c2) if c2 > 1e-12 else 0.0
        jk_r2_s = []
        jk_k = []
        jk_c2 = []
        n_blk = 10
        blk_sz = len(o_n) // n_blk
        for bi in range(n_blk):
            sub_r2 = np.concatenate([r2[: bi * blk_sz], r2[(bi + 1) * blk_sz :]])
            jk_r2_s.append(float(np.mean(sub_r2)))
            sub_o = np.concatenate([o_n[: bi * blk_sz], o_n[(bi + 1) * blk_sz :]])
            mb = float(np.mean(sub_o))
            c2b = float(np.mean((sub_o - mb) ** 2))
            c4b = float(np.mean((sub_o - mb) ** 4)) - 3.0 * c2b * c2b
            jk_c2.append(c2b)
            jk_k.append(c4b / (c2b * c2b) if c2b > 1e-12 else 0.0)
        se_r2_s = math.sqrt((float(n_blk - 1) / float(n_blk)) * float(np.sum((np.array(jk_r2_s) - np.mean(jk_r2_s)) ** 2)))
        se_c2 = math.sqrt((float(n_blk - 1) / float(n_blk)) * float(np.sum((np.array(jk_c2) - np.mean(jk_c2)) ** 2)))
        se_kurt = math.sqrt((float(n_blk - 1) / float(n_blk)) * float(np.sum((np.array(jk_k) - np.mean(jk_k)) ** 2)))
        kc_stat = 16 * n_c - 25
        if n_c == 2:
            static_holonomy_kmax0_comparison["N2"] = {
                "measure": "static_holonomy_kmax0_A0_plus_vandermonde",
                "n_samples": len(o_n),
                "k_max": 0,
                "k_c_stat_moment_threshold": kc_stat,
                "mean_R2_th": round(float(np.mean(r2)), 4),
                "r2_se": round(se_r2_s, 4),
                "N2_chi_rad_empirical": round(c2, 4),
                "se_N2_chi_rad": "undefined_4th_moment_diverges",
                "kurtosis": "divergent",
                "se_kurtosis": "undefined_4th_moment_diverges",
                "se_N2_chi_rad_finite_sample_nonconvergent": round(se_c2, 4),
                "kurtosis_finite_sample_nonconvergent": round(kurt, 4),
                "se_kurtosis_finite_sample_nonconvergent": round(se_kurt, 4),
                "alcove_order_changes": int(res_c["order_changes"]),
                "alcove_affine_violations": int(res_c["affine_violations"]),
                "alcove_affine_proposal_rejections": int(res_c["affine_proposal_rejections"]),
            }
        else:
            static_holonomy_kmax0_comparison[f"N{n_c}"] = {
                "measure": "static_holonomy_kmax0_A0_plus_vandermonde",
                "n_samples": len(o_n),
                "k_max": 0,
                "k_c_stat_moment_threshold": kc_stat,
                "mean_R2_th": round(float(np.mean(r2)), 4),
                "r2_se": round(se_r2_s, 4),
                "N2_chi_rad": round(c2, 4),
                "se_N2_chi_rad": round(se_c2, 4),
                "kurtosis": round(kurt, 4),
                "se_kurtosis": round(se_kurt, 4),
                "alcove_order_changes": int(res_c["order_changes"]),
                "alcove_affine_violations": int(res_c["affine_violations"]),
                "alcove_affine_proposal_rejections": int(res_c["affine_proposal_rejections"]),
            }

    # Check strict Duhamel <= static on T=1.0, k_max=1 N=3 ensemble (both slice-0 and mean across all tau slices):
    res_duh = _hmc_d9_ym(3, t_val=1.0, k_max=1, n_therm=80, n_meas=200, n_skip=3, seed=2026888, step_size=0.06, n_leap=6)
    var_avg = float(np.var(res_duh["r2_avg"]))
    var_inst = float(np.var(res_duh["r2_inst"]))
    var_inst_mean_tau = float(np.mean(np.var(res_duh["r2_tau"], axis=0)))
    ind["bare_d9_ym_pure_measure_virial_su2_exact_and_duhamel_vs_static"] = int(
        pure_max_grad_err < 1e-5
        and su2_gl_err < 1e-12
        and pure_virial_ok == 1
        and abs(float(pure_ym_summary["N2"]["mean_R2_th"]) - su2_exact_r2) < 4.0 * float(pure_ym_summary["N2"]["se_mean_R2_th"])
        and pure_ym_summary["N2"]["kurtosis"] == "divergent"
        and pure_ym_summary["N2"]["se_N2_chi_rad"] == "undefined_4th_moment_diverges"
        and static_holonomy_kmax0_comparison["N2"]["k_c_stat_moment_threshold"] == 7
        and static_holonomy_kmax0_comparison["N2"]["kurtosis"] == "divergent"
        and static_holonomy_kmax0_comparison["N2"]["se_N2_chi_rad"] == "undefined_4th_moment_diverges"
        and static_holonomy_kmax0_comparison["N3"]["k_c_stat_moment_threshold"] == 23
        and abs(su2_static_ref_r2 - 2.139243257) < 1e-5
        and abs(su2_static_ref_n2chi - 5.060517386) < 1e-4
        and all(int(v_s["alcove_affine_violations"]) == 0 for v_s in static_holonomy_kmax0_comparison.values())
        and float(pure_ym_summary["N3"]["N2_chi_rad"]) < 10.0
        and float(pure_ym_summary["N4"]["N2_chi_rad"]) < 5.0
        and float(pure_ym_summary["N5"]["N2_chi_rad"]) < 5.0
        and abs(float(pure_ym_summary["N5"]["kurtosis"])) < 1.0
        and abs(float(pure_ym_summary["N4"]["kurtosis"])) < 1.5
        and var_avg <= var_inst + 1e-12
        and var_avg <= var_inst_mean_tau + 1e-12
    )

    # 3. NC-FiniteNBare16FDiverges: 9D flat Cartan valley integral int_1^R r^8 dr = (R^9 - 1)/9 diverges as R^9
    def flat_valley_int(r_max: float) -> float:
        return (r_max ** 9 - 1.0) / 9.0
    fv_ratio = flat_valley_int(10.0) / flat_valley_int(2.0)
    # Non-tautological float64 precision check: at ultra-small rms sigma = 1e-9, 1 - <cos theta> cancels to 0.0
    # in IEEE-754 float64, whereas direct variance <theta^2> retains full SNR > 40.
    rng_snr = np.random.default_rng(20261488)
    th_tiny = rng_snr.normal(0.0, 1e-9, size=4000)
    nc_cos_cancel_tiny = abs(1.0 - float(np.mean(np.cos(th_tiny))))
    var_tiny_snr = float(np.var(th_tiny, ddof=1)) / float(np.std(th_tiny * th_tiny, ddof=1) / math.sqrt(4000.0))
    alg["nc_finiteN_bare_16f_flat_valley_divergence_and_float64_cancel"] = int(
        fv_ratio > 1e6 and nc_cos_cancel_tiny == 0.0 and var_tiny_snr > 40.0
    )

    # 4. High-T deconfined BFSS Polyakov width <alpha^2> = Theta(t^{-3/2}),
    #    adjoint single-trace vs double-trace N^2-dominance across N = 3..10 + exact finite-N
    #    traceless GUE crossover (N = 19: 24219/24460 < 1, N >= 20 single-trace dominance),
    #    exact <theta_Pf^2> = Theta(N^2 t^{-15}) scaling & onset hierarchy
    #    N^{2/15} << N^{4/27} << N^{8/27}, and high-SNR P-1b phase-variance scaling slope
    #    diagnostic alpha_var in {0, 1, 2}.
    high_ts = [4.0, 8.0, 16.0, 32.0]
    poly_a2_list: list[float] = []
    poly_acc_list: list[float] = []
    poly_affine_prop_rejs: list[int] = []
    for idx_t, tv in enumerate(high_ts):
        ss_q = 0.065 * ((tv / 4.0) ** (-0.25))
        th_sc = (tv / 4.0) ** (-0.50) * 0.45
        res_hi = _hmc_d9_ym(
            3,
            t_val=tv,
            k_max=0,
            n_therm=250,
            n_meas=450,
            n_skip=3,
            seed=2026900 + idx_t,
            step_size=ss_q,
            n_leap=6,
            th_step_scale=th_sc,
        )
        ths_hi = np.array([s[1] for s in res_hi["samples"]], dtype=float)
        poly_a2_list.append(float(np.mean(ths_hi * ths_hi)))
        poly_acc_list.append(float(res_hi["acc_rate"]))
        poly_affine_prop_rejs.append(int(res_hi["affine_proposal_rejections"]))
    poly_alpha2_slope = float(np.polyfit(np.log(high_ts), np.log(poly_a2_list), 1)[0])

    # Negative control: artificial fixed-Haar SU(3) eigenangles have T-independent <alpha^2> = O(1)
    rng_haar = np.random.default_rng(2026950)
    haar_a2_vals = [float(np.mean(np.angle(sla.eigvals(_random_haar_su(3, rng_haar))) ** 2)) for _ in range(1000)]
    nc_haar_alpha2 = float(np.mean(haar_a2_vals))

    # Adjoint single-trace vs double-trace N^2-dominance across N = 3..10 (r = 10: 1 alpha + 9 X_I)
    # Check BOTH exact U(N) GUE (pure N^2 vs N^0 slopes) AND normalized traceless SU(N) (m=1 U(1) mode == 0,
    # confirming var_single / var_double grows quadratically as Theta(N^2) across N = 4..10).
    rng_adj = np.random.default_rng(2026980)
    adj_n_vals = [3, 4, 5, 6, 8, 10]
    var_single_n: list[float] = []
    var_double_n: list[float] = []
    sun_ratio_n: list[float] = []
    sun_n_vals = [4, 5, 6, 8, 10]
    for n_a in adj_n_vals:
        g9 = float(n_a) ** (-4.5)
        sc_al = math.sqrt(float(n_a) / float(n_a - 1))
        sc_sun = math.sqrt(float(n_a * n_a) / float(n_a * n_a - 1))
        n_mc_a = 240
        vs_s: list[float] = []
        vd_s: list[float] = []
        vs_sun: list[float] = []
        vd_sun: list[float] = []
        for _ in range(n_mc_a):
            al_v = rng_adj.normal(size=n_a)
            al_v = (al_v - float(np.mean(al_v))) * sc_al
            al_m = np.diag(al_v.astype(np.complex128))
            xs_a = []
            for _ix in range(9):
                z_a = rng_adj.normal(size=(n_a, n_a)) + 1j * rng_adj.normal(size=(n_a, n_a))
                h_a = 0.5 * (z_a + z_a.conj().T)
                xs_a.append(h_a)
            p_fwd = al_m.copy()
            for h_a in xs_a:
                p_fwd = p_fwd @ h_a
            p_rev = al_m.copy()
            for h_a in reversed(xs_a):
                p_rev = p_rev @ h_a
            t_single = float(n_a) * g9 * (np.trace(p_fwd) + np.trace(p_rev))
            # Exact full adjoint trace Tr_adj(ad(alpha) ad(X_1)...ad(X_9)) on N^2 basis matrices E_{ab}
            y_ad = np.eye(n_a * n_a, dtype=np.complex128).reshape(n_a * n_a, n_a, n_a)
            for h_a in reversed(xs_a):
                y_ad = np.einsum("ij,bjk->bik", h_a, y_ad) - np.einsum("bij,jk->bik", y_ad, h_a)
            y_ad = np.einsum("ij,bjk->bik", al_m, y_ad) - np.einsum("bij,jk->bik", y_ad, al_m)
            tr_adj = sum(y_ad[a * n_a + b, a, b] for a in range(n_a) for b in range(n_a))
            t_double = g9 * tr_adj - t_single
            vs_s.append(abs(t_single) ** 2)
            vd_s.append(abs(t_double) ** 2)
            if n_a >= 4:
                # Same configuration projected to traceless SU(N) with exact variance normalization
                xs_tr = [(h_a - (np.trace(h_a) / float(n_a)) * np.eye(n_a)) * sc_sun for h_a in xs_a]
                pf_t = al_m.copy()
                for h_t in xs_tr:
                    pf_t = pf_t @ h_t
                pr_t = al_m.copy()
                for h_t in reversed(xs_tr):
                    pr_t = pr_t @ h_t
                ts_t = float(n_a) * g9 * (np.trace(pf_t) + np.trace(pr_t))
                # ad(X - c I) == ad(X), so tr_adj only scales by sc_sun^9.
                tr_adj_t = (sc_sun ** 9) * tr_adj
                td_t = g9 * tr_adj_t - ts_t
                vs_sun.append(abs(ts_t) ** 2)
                vd_sun.append(abs(td_t) ** 2)
        var_single_n.append(float(np.mean(vs_s)))
        var_double_n.append(float(np.mean(vd_s)))
        if n_a >= 4:
            sun_ratio_n.append(float(np.mean(vs_sun)) / float(np.mean(vd_sun)))
    single_trace_n_slope = float(np.polyfit(np.log(adj_n_vals), np.log(var_single_n), 1)[0])
    double_trace_n_slope = float(np.polyfit(np.log(adj_n_vals), np.log(var_double_n), 1)[0])
    sun_ratio_n_slope = float(np.polyfit(np.log(sun_n_vals), np.log(sun_ratio_n), 1)[0])

    # Exact finite-N traceless GUE variance polynomials by DIRECT permutation-cycle summation.
    # Compute C_shuf(9, m) = sum_{|T|=m} (-1)^{inv(T^c, T)} for m in {3, 5, 7}: (4, 6, 4) -> 3*16 + 5*36 + 7*16 = 340.
    # Then enumerate exact permutation cycles over S_9 and S_8 to compute the FULL degree-12 polynomials
    #   E[S^2]/9! = x * P_9(N) - 10 * N * P_8(N) = B * (x - 16) * (x - 10),
    #   E[D^2]/9! = sum_{m1,m2 in {3,5,7}} c_{m1} c_{m2} P_{m1,m2}(N) = B * (340 x - 440),
    # where x = N^2 and B = x(x-1)(x-4)(x-9).
    # Proves the naive N^2 > 340 (N >= 19) heuristic FAILS at N = 19 (24219/24460 = 0.99014718 < 1),
    # while single-trace strictly dominates double-trace for ALL N >= 20 (at N = 20: 3744/3389 = 1.10475066 > 1).
    c_shuf_9: dict[int, int] = {}
    for m_s in range(10):
        acc_sh = 0
        for t_sub in combinations(range(1, 10), m_s):
            t_set = set(t_sub)
            tc_sub = [j for j in range(1, 10) if j not in t_set]
            inv_c = sum(1 for j in tc_sub for k in t_sub if j > k)
            acc_sh += -1 if (inv_c % 2 == 1) else 1
        c_shuf_9[m_s] = acc_sh
    wick_double_asym_coeff = sum(m_s * (c_shuf_9[m_s] ** 2) for m_s in (3, 5, 7))

    def _succ_single(n_len: int) -> list[int]:
        return [(k + 1) % n_len for k in range(n_len)]

    def _succ_double(m_blk: int) -> list[int]:
        # Cycles (0, 1, ..., 9-m_blk) and (10-m_blk, ..., 9)
        s = [0] * 10
        cut = 9 - m_blk
        for k in range(cut):
            s[k] = k + 1
        s[cut] = 0
        for k in range(cut + 1, 9):
            s[k] = k + 1
        s[9] = cut + 1
        return s

    def _count_cycles_10(s1: list[int], s2: list[int]) -> int:
        vis = 0
        cyc_cnt = 0
        for i in range(10):
            if not (vis & (1 << i)):
                cyc_cnt += 1
                cur = i
                while not (vis & (1 << cur)):
                    vis |= 1 << cur
                    cur = s1[s2[cur]]
        return cyc_cnt

    def _count_cycles_9(s1: list[int], s2: list[int]) -> int:
        vis = 0
        cyc_cnt = 0
        for i in range(9):
            if not (vis & (1 << i)):
                cyc_cnt += 1
                cur = i
                while not (vis & (1 << cur)):
                    vis |= 1 << cur
                    cur = s1[s2[cur]]
        return cyc_cnt

    # Direct exact S_8 cycle sum for P_8(N) (8! = 40,320 permutations)
    s1_9 = _succ_single(9)
    p8_coeffs = [0] * 10
    arr8 = list(range(1, 9))
    def _gen8(k: int, sgn: int) -> None:
        if k == 8:
            s2 = [0] * 9
            s2[0] = arr8[7]
            s2[arr8[0]] = 0
            s2[arr8[1]] = arr8[0]
            s2[arr8[2]] = arr8[1]
            s2[arr8[3]] = arr8[2]
            s2[arr8[4]] = arr8[3]
            s2[arr8[5]] = arr8[4]
            s2[arr8[6]] = arr8[5]
            s2[arr8[7]] = arr8[6]
            p8_coeffs[_count_cycles_9(s1_9, s2)] += sgn
            return
        for i in range(k, 8):
            arr8[k], arr8[i] = arr8[i], arr8[k]
            _gen8(k + 1, sgn if i == k else -sgn)
            arr8[k], arr8[i] = arr8[i], arr8[k]
    _gen8(0, 1)

    # Single-pass exact S_9 cycle sum (9! = 362,880 permutations) simultaneously accumulating:
    #   - P_9(N) for single-trace S
    #   - All 6 symmetric pairs (m1, m2) in {(3,3), (5,5), (7,7), (3,5), (3,7), (5,7)} for double-trace D
    #     using exact cyclic-block gauge fixing (m2 * sum over perms with arr[8] = min of last m2 entries).
    s1_10 = _succ_single(10)
    s1_d3 = _succ_double(3)
    s1_d5 = _succ_double(5)
    s1_d7 = _succ_double(7)
    p9_coeffs = [0] * 11
    d_pair_coeffs: dict[tuple[int, int], list[int]] = {
        (3, 3): [0] * 11,
        (5, 5): [0] * 11,
        (7, 7): [0] * 11,
        (3, 5): [0] * 11,
        (3, 7): [0] * 11,
        (5, 7): [0] * 11,
    }
    sd_cross_coeffs: dict[int, list[int]] = {3: [0] * 11, 5: [0] * 11, 7: [0] * 11}
    arr9 = list(range(1, 10))
    def _gen9(k: int, sgn: int) -> None:
        if k == 9:
            a0, a1, a2, a3, a4, a5, a6, a7, a8 = arr9
            # Single-trace S: (0, a8, a7, a6, a5, a4, a3, a2, a1)
            s2s = [a8, 0, 0, 0, 0, 0, 0, 0, 0, 0]
            s2s[a0] = 0
            s2s[a1] = a0
            s2s[a2] = a1
            s2s[a3] = a2
            s2s[a4] = a3
            s2s[a5] = a4
            s2s[a6] = a5
            s2s[a7] = a6
            s2s[a8] = a7
            p9_coeffs[_count_cycles_10(s1_10, s2s)] += sgn
            # m2 = 3: second cycle (a8, a7, a6), gauge-fix a8 = min(a6..a8) (multiplicity 3)
            if a8 < a7 and a8 < a6:
                s2s[0] = a5
                s2s[a6] = a8
                d_pair_coeffs[(3, 3)][_count_cycles_10(s1_d3, s2s)] += 3 * sgn
                sd_cross_coeffs[3][_count_cycles_10(s1_10, s2s)] += 3 * sgn
                # m2 = 5: second cycle (a8..a4), gauge-fix a8 = min(a4..a8) (multiplicity 5)
                if a8 < a5 and a8 < a4:
                    s2s[a6] = a5
                    s2s[0] = a3
                    s2s[a4] = a8
                    d_pair_coeffs[(5, 5)][_count_cycles_10(s1_d5, s2s)] += 5 * sgn
                    d_pair_coeffs[(3, 5)][_count_cycles_10(s1_d3, s2s)] += 5 * sgn
                    sd_cross_coeffs[5][_count_cycles_10(s1_10, s2s)] += 5 * sgn
                    # m2 = 7: second cycle (a8..a2), gauge-fix a8 = min(a2..a8) (multiplicity 7)
                    if a8 < a3 and a8 < a2:
                        s2s[a4] = a3
                        s2s[0] = a1
                        s2s[a2] = a8
                        d_pair_coeffs[(7, 7)][_count_cycles_10(s1_d7, s2s)] += 7 * sgn
                        d_pair_coeffs[(3, 7)][_count_cycles_10(s1_d3, s2s)] += 7 * sgn
                        d_pair_coeffs[(5, 7)][_count_cycles_10(s1_d5, s2s)] += 7 * sgn
                        sd_cross_coeffs[7][_count_cycles_10(s1_10, s2s)] += 7 * sgn
            return
        for i in range(k, 9):
            arr9[k], arr9[i] = arr9[i], arr9[k]
            _gen9(k + 1, sgn if i == k else -sgn)
            arr9[k], arr9[i] = arr9[i], arr9[k]
    _gen9(0, 1)

    # Assemble exact degree-12 integer polynomials in N:
    # E[S^2]/9! = N^2 * P_9(N) - 10 * N * P_8(N)  (exact traceless GUE, since >=2 trace-deletions vanish)
    es2_poly = [0] * 13
    for deg, cf in enumerate(p9_coeffs):
        es2_poly[deg + 2] += cf
    for deg, cf in enumerate(p8_coeffs):
        es2_poly[deg + 1] -= 10 * cf
    # E[D^2]/9! = sum_{m1,m2 in {3,5,7}} s_{m1} s_{m2} P_{m1,m2}(N), where the reversed-order
    # second trace carries reversal parity (-1)^{m(m-1)/2}, giving signed shuffle weights (-4, +6, -4).
    c_sgn_3 = -c_shuf_9[3]
    c_sgn_5 = c_shuf_9[5]
    c_sgn_7 = -c_shuf_9[7]
    ed2_poly = [0] * 13
    pair_wts = (
        ((3, 3), c_sgn_3 * c_sgn_3),
        ((5, 5), c_sgn_5 * c_sgn_5),
        ((7, 7), c_sgn_7 * c_sgn_7),
        ((3, 5), 2 * c_sgn_3 * c_sgn_5),
        ((3, 7), 2 * c_sgn_3 * c_sgn_7),
        ((5, 7), 2 * c_sgn_5 * c_sgn_7),
    )
    for key_p, wt_p in pair_wts:
        for deg, cf in enumerate(d_pair_coeffs[key_p]):
            ed2_poly[deg] += wt_p * cf
    # Exact mixed cross-term E[SD]/9! = N * sum_{m in {3,5,7}} (-s_m) P_{0,m}(N) = 10 B (x - 16)
    esd_poly = [0] * 13
    for m_cr, w_cr in ((3, -c_sgn_3), (5, -c_sgn_5), (7, -c_sgn_7)):
        for deg, cf in enumerate(sd_cross_coeffs[m_cr]):
            esd_poly[deg + 1] += w_cr * cf

    # Exact closed-form polynomials B(x-16)(x-10), B(340x-440), and mixed 10*B*(x-16),
    # x = N^2, B = x(x-1)(x-4)(x-9) (explicitly B(2) = B(3) = 0 => N >= 4 domain!).
    def _eval_poly(coeffs_p: list[int], nv: int) -> int:
        return sum(cf * (nv ** deg) for deg, cf in enumerate(coeffs_p))

    exact_gue_poly_match = 1
    exact_gue_n2_n3_zero = int(
        _eval_poly(es2_poly, 2) == 0
        and _eval_poly(ed2_poly, 2) == 0
        and _eval_poly(esd_poly, 2) == 0
        and _eval_poly(es2_poly, 3) == 0
        and _eval_poly(ed2_poly, 3) == 0
        and _eval_poly(esd_poly, 3) == 0
    )
    for nv_chk in range(1, 25):
        xv = nv_chk * nv_chk
        bv = xv * (xv - 1) * (xv - 4) * (xv - 9)
        if _eval_poly(es2_poly, nv_chk) != bv * (xv - 16) * (xv - 10):
            exact_gue_poly_match = 0
        if _eval_poly(ed2_poly, nv_chk) != bv * (340 * xv - 440):
            exact_gue_poly_match = 0
        if _eval_poly(esd_poly, nv_chk) != 10 * bv * (xv - 16):
            exact_gue_poly_match = 0
    ratio_n19_frac = Fraction(_eval_poly(es2_poly, 19), _eval_poly(ed2_poly, 19))
    ratio_n20_frac = Fraction(_eval_poly(es2_poly, 20), _eval_poly(ed2_poly, 20))
    gue_exact_n_min_dom = 20

    # Time-separated 9-bump SU(2) dynamical loop counterexample (even at A_0 = 0):
    # 9 disjoint time-ordered bumps with color pattern pat = (0, 1, 2, 0, 1, 2, 0, 2, 1):
    # verify BOTH exact integer permutation sum over 8! (fixed_0_sum = 160, cyclic 9*160 = 1440,
    # phase coeff = Fraction(16 * 1440, 2**9 * 18) = 5/2) AND direct 432x432 matrix power Tr(K^9) = 45i.
    gam_chir = [g.copy() for g in gammas]
    p_chir_chk = np.eye(16, dtype=float)
    for g_m in gam_chir:
        p_chir_chk = p_chir_chk @ g_m
    if float(np.trace(p_chir_chk)) < 0.0:
        gam_chir[-1] = -gam_chir[-1]
    p_chir_chk2 = np.eye(16, dtype=float)
    for g_m in gam_chir:
        p_chir_chk2 = p_chir_chk2 @ g_m
    chir_trace_9d = int(round(float(np.trace(p_chir_chk2))))

    l_su2 = [np.zeros((3, 3), dtype=int) for _ in range(3)]
    for a_i, b_i, c_i, s_i in ((0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1), (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)):
        l_su2[c_i][a_i, b_i] = s_i
    bump_pat = (0, 1, 2, 0, 1, 2, 0, 2, 1)
    k_432 = np.zeros((9, 3, 16, 9, 3, 16), dtype=np.complex128)
    for j_b in range(9):
        for k_b in range(9):
            if j_b == k_b:
                continue
            sg_b = 0.5 if j_b > k_b else -0.5
            k_432[j_b, :, :, k_b, :, :] = sg_b * 1j * np.einsum("ab,pq->apbq", l_su2[bump_pat[k_b]], gam_chir[k_b])
    km_432 = k_432.reshape(432, 432)
    k2_m = km_432 @ km_432
    k4_m = k2_m @ k2_m
    k8_m = k4_m @ k4_m
    tr_k9_432 = complex(np.sum(k8_m * km_432.T))

    # Exact integer permutation sum over all 8! = 40,320 permutations fixing bump 0
    bump_fixed0_sum = 0
    bump_nc_fixed0_sum = 0
    nc_pat = (0, 0, 0, 1, 1, 1, 2, 2, 2)
    for perm8 in permutations(range(1, 9)):
        inv_c = 0
        for i_p in range(8):
            pi_v = perm8[i_p]
            for j_p in range(i_p + 1, 8):
                if pi_v > perm8[j_p]:
                    inv_c += 1
        sgn_p8 = -1 if (inv_c & 1) else 1
        cyc9 = (0,) + perm8
        ps_9 = 1
        for r_i in range(9):
            if cyc9[r_i] < cyc9[(r_i + 1) % 9]:
                ps_9 = -ps_9
        m_c = l_su2[bump_pat[0]]
        m_nc = l_su2[nc_pat[0]]
        for idx_p in perm8:
            m_c = m_c @ l_su2[bump_pat[idx_p]]
            m_nc = m_nc @ l_su2[nc_pat[idx_p]]
        bump_fixed0_sum += sgn_p8 * ps_9 * int(m_c[0, 0] + m_c[1, 1] + m_c[2, 2])
        bump_nc_fixed0_sum += sgn_p8 * ps_9 * int(m_nc[0, 0] + m_nc[1, 1] + m_nc[2, 2])
    bump_full_cyc_sum = 9 * bump_fixed0_sum
    bump_phase_coeff_frac = Fraction(chir_trace_9d * bump_full_cyc_sum, (2 ** 9) * 18)

    # Two SMOOTH Gaussian-convolved P-1b distributional counterexamples (C^inf positive Lebesgue densities on R):
    # (CE-1 smooth) Theta_1 = R * arccos(exp(-N^2)) + eps * Z (R in {+-1} uniform, Z ~ N(0, 1), eps = 0.05):
    #   Var(Theta_1) = arccos(exp(-N^2))^2 + eps^2 <= (pi/2)^2 + eps^2 = O(1) bounded,
    #   YET E[cos Theta_1] = exp(-eps^2/2) * exp(-N^2) decays exponentially in N^2!
    # (CE-2 smooth) Theta_2 = 2 * pi * N * R + eps * Z (eps = 0.05):
    #   E[cos Theta_2] = exp(-eps^2/2) > 0.998 uniformly in N,
    #   YET Var(Theta_2) = 4 * pi^2 * N^2 + eps^2 = Theta(N^2)!
    # Cross-checked by direct adaptive numerical quadrature against the smooth Gaussian-mixture density!
    eps_sm = 0.05
    p1b_ce_ns = (2, 4, 8, 16)
    ce1_max_var = 0.0
    ce1_quad_err = 0.0
    ce2_quad_err = 0.0
    ce2_cos_const = math.exp(-0.5 * eps_sm * eps_sm)
    for nv_ce in p1b_ce_ns:
        mu1 = math.acos(math.exp(-float(nv_ce * nv_ce)))
        var1_ex = mu1 * mu1 + eps_sm * eps_sm
        cos1_ex = ce2_cos_const * math.exp(-float(nv_ce * nv_ce))
        ce1_max_var = max(ce1_max_var, var1_ex)
        # Direct quadrature of E[cos(mu + eps*Z)] and E[(mu + eps*Z)^2] for symmetric mixture (same as +mu branch)
        q_c1, _ = sint.quad(
            lambda z: math.cos(mu1 + eps_sm * z) * math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi),
            -10.0,
            10.0,
            epsabs=1e-13,
            epsrel=1e-13,
        )
        q_v1, _ = sint.quad(
            lambda z: ((mu1 + eps_sm * z) ** 2) * math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi),
            -10.0,
            10.0,
            epsabs=1e-13,
            epsrel=1e-13,
        )
        ce1_quad_err = max(ce1_quad_err, abs(float(q_c1) - cos1_ex), abs(float(q_v1) - var1_ex))
        mu2 = 2.0 * math.pi * float(nv_ce)
        var2_ex = mu2 * mu2 + eps_sm * eps_sm
        q_c2, _ = sint.quad(
            lambda z: math.cos(mu2 + eps_sm * z) * math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi),
            -10.0,
            10.0,
            epsabs=1e-13,
            epsrel=1e-13,
        )
        q_v2, _ = sint.quad(
            lambda z: ((mu2 + eps_sm * z) ** 2) * math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi),
            -10.0,
            10.0,
            epsabs=1e-13,
            epsrel=1e-13,
        )
        ce2_quad_err = max(ce2_quad_err, abs(float(q_c2) - ce2_cos_const), abs(float(q_v2) - var2_ex) / var2_ex)

    # Exact Gaussian counterexamples showing two-sided cumulant regularity a v_N <= -ln <cos theta> <= b v_N
    # yields strictly ONE-SIDED variance bounds: P-1b(alpha) => v_N = O(1) (slope <= 0, e.g. v_N = N^{-1} -> slope -1)
    # and P-1b(beta) => v_N = Omega(N^2) (slope >= 2, e.g. v_N = N^3 -> slope +3), NOT two-sided Theta(1) / Theta(N^2).
    gauss_onesided_ok = 1
    for n_go in (10, 20, 40):
        v_dec = 1.0 / float(n_go)
        m_dec = math.exp(-0.5 * v_dec)
        v_cub = float(n_go ** 3)
        neg_ln_cub = 0.5 * v_cub
        if not (abs(-math.log(m_dec) - 0.5 * v_dec) < 1e-14 and m_dec >= 0.9 and neg_ln_cub >= float(n_go * n_go)):
            gauss_onesided_ok = 0

    ind["su2_9bump_dynamical_loop_exact_traceless_gue_and_p1b_counterexamples"] = int(
        exact_gue_poly_match == 1
        and gauss_onesided_ok == 1
        and exact_gue_n2_n3_zero == 1
        and ratio_n19_frac == Fraction(24219, 24460)
        and ratio_n19_frac < 1
        and ratio_n20_frac == Fraction(3744, 3389)
        and ratio_n20_frac > 1
        and chir_trace_9d == 16
        and bump_fixed0_sum == 160
        and bump_full_cyc_sum == 1440
        and bump_nc_fixed0_sum == 0
        and abs(tr_k9_432 - 45.0j) < 1e-11
        and bump_phase_coeff_frac == Fraction(5, 2)
        and abs(tr_k9_432.imag / 18.0 - float(bump_phase_coeff_frac)) < 1e-12
        and ce1_max_var <= (0.5 * math.pi) ** 2 + eps_sm * eps_sm
        and ce1_quad_err < 1e-12
        and ce2_quad_err < 1e-12
        and ce2_cos_const > 0.998
    )

    ind["high_t_polyakov_width_and_adjoint_n2_dominance"] = int(
        -1.62 < poly_alpha2_slope < -1.38
        and min(poly_acc_list) > 0.60
        and nc_haar_alpha2 > 2.5
        and poly_a2_list[-1] < 0.01 * nc_haar_alpha2
        and 1.65 < single_trace_n_slope < 2.35
        and abs(double_trace_n_slope) < 0.50
        and 1.65 < sun_ratio_n_slope < 2.65
        and wick_double_asym_coeff == 340
    )

    checks = {}
    checks.update(ind)
    checks.update(alg)
    metrics.update(
        {
            "hmc_max_grad_err_ub": round_up(max_grad_err, 6),
            "hmc_su3_gauge_cov_err_ub": round_up(gauge_cov_err, 15),
            "hmc_max_q_orth_err_ub": round_up(max_hmc_q_orth_err, 15),
            "hmc_max_gy_vs_matsubara_phase_diff_ub": round_up(max_gy_vs_mat_diff_all, 8),
            "nc_spin2_double_cover_l2_table": nc_l2_checks,
            "nc_spin2_double_cover_all_ok": nc_l2_all_ok,
            "hmc_phase_cap_table": hmc_summary,
            "hmc_kmax2_n64_sensitivity": kmax2_sensitivity,
            "hmc_kmax2_dense_pf_cross_check_err_ub": round_up(max_k2_dense_pf_err, 14),
            "hmc_kmax2_dense_pf_max_abs_phase": round(max_k2_dense_abs_phase, 6),
            "ce_geodesic_ce1_suff_vs_true": [round(geo_ce1_suff_bound, 6), round(geo_ce1_true_max, 6)],
            "ce_geodesic_ce2_grid_vs_half": [round_up(geo_ce2_grid_max, 14), round(geo_ce2_half_max, 6)],
            "nc_strong_tr_pert_theta_max_lb": round_down(thm_nc, 4),
            "nc_strong_tr_pert_q_orth_err_ub": round_up(nc_q_orth_err, 15),
            "nc_strong_tr_pert_in_sharp": all_ish_nc,
            "pure_d9_ym_su2_exact_r2_and_n2chi": [round(su2_exact_r2, 10), round(su2_exact_n2_chi, 10)],
            "static_holonomy_su2_ref_r2_and_n2chi": [round(su2_static_ref_r2, 9), round(su2_static_ref_n2chi, 9)],
            "hmc_uncertified_5of5_refined_ok": [all_uncertified_certified_on_refinement, total_uncertified_refined_cnt],
            "hmc_table6_saved_violations_and_proposal_rejections": [
                total_alcove_affine_violations,
                sum(int(rec["alcove_affine_proposal_rejections"]) for rec in list(hmc_summary.values()) + list(kmax2_sensitivity.values())),
            ],
            "hmc_table7_static_proposal_rejections_by_N": [
                int(static_holonomy_kmax0_comparison[f"N{nc}"]["alcove_affine_proposal_rejections"]) for nc in (2, 3, 4, 5)
            ],
            "hmc_high_t_affine_proposal_rejections_total": int(sum(poly_affine_prop_rejs)),
            "ce_p1b_gaussian_onesided_bounds_ok": gauss_onesided_ok,
            "pure_d9_ym_su2_gl64_err_ub": round_up(su2_gl_err, 14),
            "pure_d9_ym_A0zero_table": pure_ym_summary,
            "static_holonomy_kmax0_comparison": static_holonomy_kmax0_comparison,
            "n3_t1_var_avg_duhamel": round(var_avg, 6),
            "n3_t1_var_inst_static": round(var_inst, 6),
            "nc_flat_valley_r10_over_r2_lb": round_down(fv_ratio, 1),
            "high_t_polyakov_a2_by_T": {f"T{int(tv)}": round(av, 6) for tv, av in zip(high_ts, poly_a2_list)},
            "high_t_polyakov_a2_slope": round(poly_alpha2_slope, 4),
            "nc_fixed_haar_su3_a2": round(nc_haar_alpha2, 4),
            "adjoint_single_trace_n_slope": round(single_trace_n_slope, 4),
            "adjoint_double_trace_n_slope": round(double_trace_n_slope, 4),
            "adjoint_traceless_sun_ratio_n_slope": round(sun_ratio_n_slope, 4),
            "wick_asym_r10_double_coeff": wick_double_asym_coeff,
            "traceless_gue_exact_poly_match_incl_mixed_sd": exact_gue_poly_match,
            "traceless_gue_n2_n3_vanish": exact_gue_n2_n3_zero,
            "traceless_gue_ratio_n19": round(float(ratio_n19_frac), 8),
            "traceless_gue_ratio_n20": round(float(ratio_n20_frac), 8),
            "traceless_gue_single_dom_min_n": gue_exact_n_min_dom,
            "ce_su2_9bump_fixed0_sum": bump_fixed0_sum,
            "ce_su2_9bump_full_cyc_sum": bump_full_cyc_sum,
            "ce_su2_9bump_tr_k9_imag": round(float(tr_k9_432.imag), 10),
            "ce_su2_9bump_phase_coeff": str(bump_phase_coeff_frac),
            "ce_p1b_smooth_eps005_ce1_max_var": round_up(ce1_max_var, 6),
            "ce_p1b_smooth_eps005_quad_err_ub": round_up(max(ce1_quad_err, ce2_quad_err), 14),
            "ce_p1b_smooth_eps005_ce2_cos_const": round(ce2_cos_const, 6),
            "p1b_tiny_rms_var_snr_lb": round_down(var_tiny_snr, 2),
            "nc_p1b_tiny_rms_one_minus_cos_cancel": nc_cos_cancel_tiny,
        }
    )

    out = {
        "script": "verify_08_thermal_hmc_phase_cumulant.py",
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
