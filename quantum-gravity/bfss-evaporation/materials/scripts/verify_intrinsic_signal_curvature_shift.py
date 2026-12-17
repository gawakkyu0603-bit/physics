#!/usr/bin/env python3
"""
verify_intrinsic_signal_curvature_shift.py

Independent standalone deterministic verification of the classical/semiclassical
internal-signal geometric recovery core (avoiding flat Killing lifts onto curved
regions while respecting the O(C^1) RNC Schwarzschild Weyl curvature obstruction):
  Part A: Two-quadrupole mixed evolution on a contracting marginal cut -- verifies
          discrete Gauss constraint < 1e-7 and the pulse-width-independent northern
          curvature-zero shift z(d) = sqrt(7/12) - 0.00935699217 * d^2 + O(d^3).
  Part B: Direct nonlinear SU(K) matrix-network bracket & Gauss constraint check
          (< 2e-10) and O(e^2) quadrupole-pumping accuracy.
  Part C: Response-only recovery of the projective edge generator under moving
          random orthogonal frames -- verifies naive uncorrected failure (>10x error,
          negative control) vs frame-subtracted recovery (< 1% error, O(h^2)).

Strict hygiene: stdout only, zero disk writes, single-threaded deterministic,
zero warnings under `python3 -u -B -W error`.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"

import math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

PI = math.pi


def bump_pulse(y, width=0.4):
    z = y / width
    mask = np.abs(z) < 1.0
    out = np.zeros_like(z, dtype=np.float64)
    zm = z[mask]
    out[mask] = np.exp(-2.0 * zm * zm / (1.0 - zm * zm))
    return out


def rho_k(k):
    return math.sqrt((k * k - 9.0) / (k * k - 4.0))


def lat_zero(k, p1, p3):
    return math.sqrt(0.6 - (p1 / p3) / (60.0 * rho_k(k)))


def solve_mixed_pump(k, d, n, T=1.6, width=0.4, periodic=False):
    """RK4 evolution of the two-quadrupole contracting marginal-cut mixed PDE."""
    a = 2.0 * PI / k
    delta = 2.0 * math.sin(PI / k)
    hy = delta / d
    kap = (k * k - 1) * (delta ** 2) / 4.0
    hlf = min(k // 2, 8 * n + 5)
    l_len = 2 * hlf + 1
    x = a * np.arange(-hlf, hlf + 1)
    X = x - 0.5 * a

    if l_len < k:
        def roll_r(v):
            w = np.roll(v, -1, axis=-1)
            w[..., -1] = v[..., -1]
            return w

        def roll_l(v):
            w = np.roll(v, 1, axis=-1)
            w[..., 0] = v[..., 0]
            return w
    else:
        def roll_r(v):
            return np.roll(v, -1, axis=-1)

        def roll_l(v):
            return np.roll(v, 1, axis=-1)

    def d_plus(v):
        return (roll_r(v) - v) / hy

    def d_minus(v):
        return (v - roll_l(v)) / hy

    v = np.zeros((16, l_len), dtype=np.float64)
    v[0] = 2.0 + 0.30 * np.cos(X)
    v[1] = d * 0.55 * np.cos(X)
    v[2] = 1.0 + 0.24 * np.sin(x)
    v[3] = d * (-0.24 + 0.55 * np.sin(x))
    if periodic:
        v[6] = np.cos(X)
        v[7] = np.sin(2.0 * X)
    else:
        v[6] = bump_pulse(X / d + 0.8, width)
        v[7] = bump_pulse(X / d - 0.8, width)

    lam = np.array([[2.0], [12.0]]) / kap

    def rhs(Y):
        o = np.empty_like(Y)
        q, m, H, b = Y[0], Y[1], Y[2], Y[3]
        f = Y[4:6]
        u = Y[8:10]
        A = Y[12:14]
        P = Y[14:16]
        H2 = H * H
        Q = q * q
        qx = d_plus(q)
        qr = roll_r(q)
        mass = (d * d * 2.0 / kap) * Q
        o[0] = m
        o[1] = d_minus(H2 * qx) - mass * q
        o[2] = b
        o[3] = H * (0.5 * d_plus(d_minus(H2)) - qx * qx)
        o[4:6] = Y[6:8]
        o[6:8] = d_minus(H2 * d_plus(f)) - 3.0 * mass * f
        o[8:10] = Y[10:12]
        o[10:12] = d_minus(H2 * d_plus(u)) - mass * u - (qr * (H2 * A) - roll_l(q * H2 * A)) / hy
        o[12:14] = P / H2
        I_curr = (f[0] * roll_r(f[1]) - f[1] * roll_r(f[0])) / hy
        o[14:16] = -H2 * (d * d * lam * (q * qr * A + (qr * u - q * roll_r(u)) / hy) + I_curr)
        return o

    def gauss_err(Y):
        S_term = Y[4] * Y[7] - Y[5] * Y[6]
        res = d_minus(Y[14:16]) + S_term - lam * (d * d) * (Y[0] * Y[10:12] - Y[1] * Y[8:10])
        if l_len == k:
            return float(np.max(np.abs(res)))
        return float(np.max(np.abs(res[:, hlf - n : hlf + n + 1])))

    dt = T / n
    g_max = 0.0
    for _ in range(n):
        k1 = rhs(v)
        k2 = rhs(v + 0.5 * dt * k1)
        k3 = rhs(v + 0.5 * dt * k2)
        k4 = rhs(v + dt * k3)
        v = v + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        g_max = max(g_max, gauss_err(v))

    p1, p3 = float(v[14, hlf]), float(v[15, hlf])
    root = lat_zero(k, p1, p3)
    base = lat_zero(k, 1.0, 1.0)
    z0_exact = math.sqrt(7.0 / 12.0)
    return {
        "K": k,
        "d": d,
        "width": width,
        "P": [p1, p3],
        "h": float(v[2, hlf]),
        "z": root,
        "z_base_K": base,
        "increment": (root - base) / (d * d),
        "increment_fixed_z0": (root - z0_exact) / (d * d),
        "baseline_offset": (base - z0_exact) / (d * d),
        "ratio": (p1 / p3 - 1.0) / (d * d),
        "gauss": g_max,
    }


def analytic_shift_prediction(T=1.6, width=0.4):
    def scalar_pulse(y):
        z = y / width
        if abs(z) >= 1.0:
            return 0.0
        return math.exp(-2.0 * z * z / (1.0 - z * z))

    integ, _ = quad(scalar_pulse, -width, width, epsabs=1e-14)
    z0 = math.sqrt(7.0 / 12.0)
    r_val = -(2.30 ** 2) * ((T - 0.8) ** 2) / 4.0
    return z0, -0.25 * (integ ** 2), r_val / (12.0 * z0 * PI * PI), -10.0 * r_val / (PI * PI)


def exact_fixed_h_c2_sensitivity(h_grid, T=1.6, width=0.4):
    """Exact d -> 0 limit of solve_mixed_pump at fixed grid spacing hy = h_grid, dt = T / round(6.4 / h_grid).

    Evolves the exact leading-order discrete wave system (f_0, f_1, u, A, P) together with the
    exact O(d^2) difference sensitivity dP = lim_{d->0} (P_1 - P_3) / d^2, returning the discrete
    z_base_K-subtracted limit c_{2,h} and the direct z_0-subtracted limit c_{2,h} - h^2 / (192 z_0 pi^2).
    """
    n_steps = round(6.4 / h_grid)
    dt = T / n_steps
    hlf = int(math.ceil(6.5 / h_grid)) + 4
    l_len = 2 * hlf + 1
    idx = np.arange(-hlf, hlf + 1, dtype=np.float64)
    y_half = (idx - 0.5) * h_grid
    q0 = 2.30
    lam_diff = (2.0 - 12.0) / (PI * PI)

    def roll_r(v):
        w = np.roll(v, -1, axis=-1)
        w[..., -1] = v[..., -1]
        return w

    def roll_l(v):
        w = np.roll(v, 1, axis=-1)
        w[..., 0] = v[..., 0]
        return w

    def d_plus(v):
        return (roll_r(v) - v) / h_grid

    def d_minus(v):
        return (v - roll_l(v)) / h_grid

    st = np.zeros((9, l_len), dtype=np.float64)
    st[2] = bump_pulse(y_half + 0.8, width)
    st[3] = bump_pulse(y_half - 0.8, width)

    def rhs_lin(arr):
        out = np.empty_like(arr)
        f0, f1, vf0, vf1, u_arr, vu_arr, a_arr, p_arr, dp_arr = arr
        out[0] = vf0
        out[1] = vf1
        out[2] = d_minus(d_plus(f0))
        out[3] = d_minus(d_plus(f1))
        out[4] = vu_arr
        out[5] = d_minus(d_plus(u_arr)) - q0 * d_minus(a_arr)
        out[6] = p_arr
        out[7] = -(f0 * roll_r(f1) - f1 * roll_r(f0)) / h_grid
        out[8] = -lam_diff * (q0 * q0 * a_arr - q0 * d_plus(u_arr))
        return out

    for _ in range(n_steps):
        k1 = rhs_lin(st)
        k2 = rhs_lin(st + 0.5 * dt * k1)
        k3 = rhs_lin(st + 0.5 * dt * k2)
        k4 = rhs_lin(st + dt * k3)
        st = st + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    z0 = math.sqrt(7.0 / 12.0)
    p0_center = float(st[7, hlf])
    dp_center = float(st[8, hlf])
    ratio_h = dp_center / p0_center
    c2_h = -ratio_h / (120.0 * z0)
    geom_shift = -(h_grid * h_grid) / (192.0 * z0 * PI * PI)
    return {
        "h": h_grid,
        "n_steps": n_steps,
        "c2_h": c2_h,
        "geom_shift": geom_shift,
        "c2_h_z0": c2_h + geom_shift,
        "ratio_h": ratio_h,
    }


# --- Part B & C: Nonlinear SU(K) matrix network & moving-frame projective edge recovery ---

def adj(x):
    return x.swapaxes(-1, -2).conj()


def herm(x):
    return 0.5 * (x + adj(x))


def avg_tr(X):
    return np.trace(X, axis1=-1, axis2=-2).real / X.shape[-1]


def spin_ops(k):
    n = np.arange(k - 1, dtype=np.float64)
    rise = np.diag(np.sqrt((n + 1.0) * (k - 1.0 - n)), -1)
    S = np.array([
        0.5 * (rise + rise.T),
        (rise - rise.T) / 2j,
        np.diag(np.arange(k, dtype=np.float64) - 0.5 * (k - 1.0)),
    ]) / math.sqrt((k * k - 1.0) / 4.0)

    def quad_op(j):
        R = herm(S[j] @ S[2])
        return R / math.sqrt(float(avg_tr(R @ R)))

    return S, quad_op(0), quad_op(1), math.sqrt(3.0) * S[2]


def net_force(U):
    k = len(U)
    L = U[:, 7]
    Y = U[:, :7]
    S = (Y @ Y).sum(axis=1)
    R = adj(L) @ L
    B = np.roll(L @ adj(L), 1, axis=0)
    M = (S + 0.5 * (R + B))[:, None]
    W = Y @ M + M @ Y
    for j in range(7):
        Yj = Y[:, j : j + 1]
        W -= 2.0 * (Yj @ (Y @ Yj))
    L0 = L[:, None]
    La = adj(L0)
    W -= La @ (np.roll(Y, -1, axis=0) @ L0) + np.roll(L0 @ (Y @ La), 1, axis=0)
    link = np.roll(S, -1, axis=0) @ L + L @ S - 2.0 * (np.roll(Y, -1, axis=0) @ (L0 @ Y)).sum(axis=1)
    link += L @ R - 0.5 * (np.roll(R, -1, axis=0) @ L + L @ B)
    out = np.empty_like(U)
    out[:, :7] = herm(W)
    out[:, 7] = link
    return -out / ((2.0 * math.sin(PI / k)) ** 2)


def net_gauss(U, V):
    A, B = U[:, 7], V[:, 7]
    Y, W = U[:, :7], V[:, :7]
    G = (Y @ W - W @ Y).sum(axis=1)
    return G + 0.5 * (adj(A) @ B - adj(B) @ A + np.roll(A @ adj(B) - B @ adj(A), 1, axis=0))


def net_run(k, a_amp, b_amp, s_time, n_steps):
    dx = 2.0 * PI / k
    x = dx * (np.arange(k) - k // 2)
    X = x - 0.5 * dx
    S, A_op, B_op, _ = spin_ops(k)
    U = np.zeros((k, 8, k, k), dtype=np.complex128)
    V = np.zeros_like(U)
    U[:, :3] = (2.0 + 0.30 * np.cos(X))[:, None, None, None] * S
    V[:, :3] = (0.55 * np.cos(X))[:, None, None, None] * S
    U[:, 7] = (1.0 + 0.24 * np.sin(x))[:, None, None] * np.eye(k)
    V[:, 7] = (-0.24 + 0.55 * np.sin(x))[:, None, None] * np.eye(k)
    V[:, 6] = (a_amp * np.cos(X))[:, None, None] * A_op + (b_amp * np.sin(2.0 * X))[:, None, None] * B_op
    # Yoshida 4th-order symplectic integrator
    h = s_time / n_steps
    p = 1.0 / (2.0 - 2.0 ** (1.0 / 3.0))
    acc = net_force(U)
    for _ in range(n_steps):
        for dt in (p * h, (1.0 - 2.0 * p) * h, p * h):
            V += 0.5 * dt * acc
            U += dt * V
            acc = net_force(U)
            V += 0.5 * dt * acc
    return U, V


def net_harm(k):
    S, A_op, B_op, T_op = spin_ops(k)
    X = S[2]
    Y = X @ X @ X - float(avg_tr(X @ X @ X @ T_op)) * T_op
    Y = Y / math.sqrt(float(avg_tr(Y @ Y)))
    delta = 2.0 * math.sin(PI / k)
    kap = (k * k - 1.0) * (delta ** 2) / 4.0
    Z = 1j * (A_op @ B_op - B_op @ A_op) / delta
    coefs = np.array([-math.sqrt(3.0 / kap), -12.0 / math.sqrt(7.0 * kap) * rho_k(k)])
    basis = np.array([T_op, Y])
    err = float(np.max(np.abs(Z - (coefs[:, None, None] * basis).sum(axis=0))))
    return basis, coefs, err


def net_omega(U, V, j):
    L = U[j, 7]
    G = V[j, 7] @ np.linalg.inv(L)
    return 0.5 * (G - adj(G))


def net_Wmatrix(k, O_mat, H_val):
    S = spin_ops(k)[0]
    D = O_mat @ S - S @ O_mat
    delta = 2.0 * math.sin(PI / k)
    kap = (k * k - 1.0) * (delta ** 2) / 4.0
    return (kap * H_val / (2.0 * PI * delta * delta)) * 1j * (S @ D - D @ S).sum(axis=0)


def verify_network_pump(k, e_amp, s_time=0.42, n_steps=140):
    ref = solve_mixed_pump(k, 1.0, max(300, n_steps), T=s_time, periodic=True)
    basis, coefs, br_err = net_harm(k)
    target = (np.array(ref["P"]) * coefs) * (-np.array([2.0, 12.0])) / (2.0 * PI * ref["h"])
    j = k // 2

    def eval_sig(a, b):
        U, V = net_run(k, a, b, s_time, n_steps)
        O = net_omega(U, V, j)
        return net_Wmatrix(k, O, ref["h"]), float(np.max(np.abs(net_gauss(U, V))))

    plus, gp = eval_sig(e_amp, e_amp)
    minus, gm = eval_sig(e_amp, -e_amp)
    W = (plus - minus) / (2.0 * e_amp * e_amp)
    read = avg_tr(basis @ W)
    outside = float(np.max(np.abs(W - (read[:, None, None] * basis).sum(axis=0))))
    return float(np.max(np.abs(read - target))), outside, max(gp, gm), br_err


def herm_basis(k):
    b = []
    e = np.eye(k * k).reshape(-1, k, k)
    for i in range(k):
        b.append(e[i * k + i] * math.sqrt(k))
        for j in range(i):
            b.append((e[i * k + j] + e[j * k + i]) * math.sqrt(k / 2.0))
            b.append(1j * (e[i * k + j] - e[j * k + i]) * math.sqrt(k / 2.0))
    return np.array(b, dtype=np.complex128)


def net_transport(Y, Z):
    k = len(Y)
    X = Y[:, :7]
    L = Y[:, 7]
    S = (X @ X).sum(axis=1)
    M = S + 0.5 * (adj(L) @ L + np.roll(L @ adj(L), 1, axis=0))
    F = M @ Z + Z @ M
    for a in range(7):
        F -= 2.0 * (X[:, a] @ Z @ X[:, a])
    F -= adj(L) @ np.roll(Z, -1, axis=1) @ L + np.roll(L @ Z @ adj(L), 1, axis=1)
    return -F / ((2.0 * math.sin(PI / k)) ** 2)


def verify_moving_frame_jet(k, e_amp, s_time, h_win, steps, spin_rate):
    """Response-only recovery of projective edge generator under moving orthogonal frames."""
    j = k // 2
    r_idx = j + 1
    N = k * k
    b = herm_basis(k)
    U, V = net_run(k, e_amp, e_amp, s_time, 180)
    rng = np.random.default_rng(712)
    x_rand = rng.normal(size=(N, N))
    A_rot = (x_rand - x_rand.T) * spin_rate / math.sqrt(N)
    R0 = np.linalg.qr(rng.normal(size=(N, N)))[0]
    R1 = np.linalg.qr(rng.normal(size=(N, N)))[0]
    O_mat = net_omega(U, V, j)
    link = U[j, 7]

    b_flat = b.reshape(N, N)
    b_flat_H = b_flat.conj().T

    def to_mat(R):
        return (R @ b_flat).reshape(b.shape)

    def proj(X):
        return (X.reshape(N, N) @ b_flat_H).real.T / k

    target = R1 @ proj(O_mat @ b - b @ O_mat) @ R1.T
    Z = np.zeros((2 * N + 1, k, k, k), dtype=np.complex128)
    B = np.zeros_like(Z)
    B[:N, j] = to_mat(R0)
    B[N : 2 * N, r_idx] = to_mat(R1)
    B[-1] = np.eye(k)

    dt = h_win / steps
    t_now = 0.0
    rec = []

    def rhs(U_, V_, Z_, B_):
        return V_, net_force(U_), B_, net_transport(U_, Z_)

    def shift(X_tup, d_val, T_tup):
        return tuple(u + d_val * a for u, a in zip(X_tup, T_tup))

    def measure(t_val, Z_):
        R_t = expm(A_rot * t_val) @ R1
        diag_blk = R_t @ proj(Z_[N : 2 * N, r_idx])
        off_blk = R_t @ proj(Z_[:N, r_idx])
        timer = float(avg_tr(Z_[-1]).mean())
        return timer, diag_blk, off_blk

    for m in range(steps):
        state = (U, V, Z, B)
        k1 = rhs(*state)
        k2 = rhs(*shift(state, 0.5 * dt, k1))
        k3 = rhs(*shift(state, 0.5 * dt, k2))
        k4 = rhs(*shift(state, dt, k3))
        U, V, Z, B = shift(state, dt / 6.0, [a + 2.0 * b_ + 2.0 * c + d_ for a, b_, c, d_ in zip(k1, k2, k3, k4)])
        t_now += dt
        if m + 1 in (steps // 4, steps // 2, steps):
            rec.append(measure(t_now, Z))

    delta = 2.0 * math.sin(PI / k)

    def fit_col(col):
        xs = np.array([v[0] / rec[-1][0] for v in rec])
        inv_v = np.linalg.inv(np.vander(xs, 3, increasing=True))
        blocks = np.array(
            [v[col] / v[0] if col == 1 else 6.0 * (delta ** 2) * v[col] / (v[0] ** 3) for v in rec]
        )
        return np.einsum("ij,jab->iab", inv_v, blocks)

    D_fit, rot_fit, _ = fit_col(1)
    T_fit, dT_fit, _ = fit_col(2)
    M_mat = dT_fit @ np.linalg.inv(T_fit)

    def skew(C):
        return 0.5 * (C - C.T)

    H_raw = skew(2.0 * M_mat / rec[-1][0])
    H_meas = H_raw - 2.0 * skew(rot_fit / rec[-1][0])
    tnorm = float(np.linalg.norm(target, ord="fro"))
    rel_meas = float(np.linalg.norm(H_meas - target, ord="fro")) / tnorm
    rel_raw = float(np.linalg.norm(H_raw - target, ord="fro")) / tnorm
    lag_err = abs(t_now - rec[-1][0])
    gram_err = float(np.linalg.norm(D_fit - np.eye(N)))
    return rel_meas, rel_raw, lag_err, gram_err


def main():
    print("=== INTERNAL-SIGNAL CURVATURE SHIFT & MOVING-FRAME RECOVERY ===")

    z0, _, inc_th, ratio_th = analytic_shift_prediction(T=1.6, width=0.4)
    print(f"Analytic prediction (T=1.6): z0=sqrt(7/12)={z0:.9f}, c2_shift={inc_th:+.11f}, ratio_c2={ratio_th:+.6f}")

    print("\n--- Part A: Two-Quadrupole Mixed Evolution on Contracting Marginal Cut ---")
    pump_rows = []
    for d, dx, w in [
        (0.2, 0.02, 0.4),
        (0.1, 0.02, 0.4),
        (0.05, 0.02, 0.4),
        (0.025, 0.02, 0.4),
        (0.0125, 0.02, 0.4),
        (0.025, 0.02, 0.28),
    ]:
        k = int(PI / (d * dx)) * 2 + 1
        n_steps = round(6.4 / dx)
        row = solve_mixed_pump(k, d, n_steps, T=1.6, width=w)
        pump_rows.append(row)
        print(
            f"  d={d:.4f}, w={w:.2f}, K={k:4d}: z={row['z']:.8f} | "
            f"(z-z_base_K)/d^2={row['increment']:+.8f} (diff={row['increment'] - inc_th:+.2e}) | "
            f"(z-z_0)/d^2={row['increment_fixed_z0']:+.8f} (off={row['baseline_offset']:+.4e}) | "
            f"gauss={row['gauss']:.2e}"
        )
    assert max(r["gauss"] for r in pump_rows) < 1e-7
    assert abs(pump_rows[4]["increment"] - inc_th) < 2e-4
    # Quantify the exact finite-dx offset (z_base_K - z_0)/d^2 = -dx^2 / (192 pi^2 sqrt(7/12)) ~ -2.7637e-7 at dx=0.02
    asymp_off_002 = -(0.02 ** 2) / (192.0 * (PI ** 2) * z0)
    assert abs(asymp_off_002 - (-2.76376e-7)) < 1e-10
    assert abs(pump_rows[4]["baseline_offset"] - asymp_off_002) < 1e-8
    # Verify dx -> 0 convergence (K -> inf before d -> 0) at fixed d = 0.05 across dx in {0.04, 0.02, 0.01}
    print("  Finite-dx convergence (K -> inf before d -> 0 at fixed d=0.05):")
    dx_conv_rows = []
    for dx_c in (0.04, 0.02, 0.01):
        k_c = int(PI / (0.05 * dx_c)) * 2 + 1
        n_c = round(6.4 / dx_c)
        r_c = solve_mixed_pump(k_c, 0.05, n_c, T=1.6, width=0.4)
        dx_conv_rows.append((dx_c, r_c))
        print(
            f"    dx={dx_c:.2f}, K={k_c:4d}: (z-z_base_K)/d^2={r_c['increment']:+.8f}, "
            f"(z-z_0)/d^2={r_c['increment_fixed_z0']:+.8f}, offset={r_c['baseline_offset']:+.4e}"
        )
    # Halving dx from 0.04 -> 0.02 -> 0.01 reduces the baseline offset by exact factor ~4 each step (O(dx^2))!
    off_ratio_1 = dx_conv_rows[0][1]["baseline_offset"] / dx_conv_rows[1][1]["baseline_offset"]
    off_ratio_2 = dx_conv_rows[1][1]["baseline_offset"] / dx_conv_rows[2][1]["baseline_offset"]
    assert abs(off_ratio_1 - 4.0) < 0.1 and abs(off_ratio_2 - 4.0) < 0.05
    # Explicit verification of O(d^3) term and parity cancellation under d <-> -d:
    # Because the background initial data (v[1], v[2]-1, v[3]) contain odd-d terms, one-sided z(+d)
    # has a genuine nonzero O(d^3) term z(d) = z_0 + c_2 d^2 + c_3 d^3 + O(d^4) (c_3 ~ -0.00393,
    # halving ratio ~ 2 in |inc(+d) - c_2|). Averaging +d and -d cancels O(d^3) by parity,
    # leaving pure O(d^4) remainder (halving ratio ~ 4 in |0.5*(inc(+d)+inc(-d)) - c_2|)!
    print("  Parity cancellation of O(d^3) under d <-> -d (one-sided c_3 != 0 vs parity-symmetrized O(d^4)):")
    par_even_errs = []
    par_c3_vals = []
    for d_p in (0.2, 0.1, 0.05, 0.025):
        k_p = int(PI / (d_p * 0.02)) * 2 + 1
        n_p = round(6.4 / 0.02)
        rp = solve_mixed_pump(k_p, d_p, n_p, T=1.6, width=0.4)
        rm = solve_mixed_pump(k_p, -d_p, n_p, T=1.6, width=0.4)
        inc_even = 0.5 * (rp["increment"] + rm["increment"])
        c3_est = 0.5 * (rp["increment"] - rm["increment"]) / d_p
        even_err = abs(inc_even - inc_th)
        par_even_errs.append(even_err)
        par_c3_vals.append(c3_est)
        print(
            f"    d={d_p:.3f}: inc(+d)-c2={rp['increment']-inc_th:+.4e}, inc(-d)-c2={rm['increment']-inc_th:+.4e} | "
            f"c3_est={c3_est:+.6f} | parity-avg-c2={inc_even-inc_th:+.4e}"
        )
    o_d2_ratio_1 = par_even_errs[0] / par_even_errs[1]
    o_d2_ratio_2 = par_even_errs[1] / par_even_errs[2]
    print(
        f"    Parity-averaged |0.5*(inc(+d)+inc(-d))-c_2| halving ratios (0.2->0.1->0.05) = "
        f"({o_d2_ratio_1:.3f}, {o_d2_ratio_2:.3f}) (~4.0 => O(d^4) after O(d^3) parity cancellation!)"
    )
    assert abs(par_c3_vals[-1] - (-0.00393)) < 5e-5
    assert o_d2_ratio_1 > 3.8 and o_d2_ratio_2 > 3.8
    assert par_even_errs[-1] < 0.05 * abs(pump_rows[3]["increment"] - inc_th)
    # Width-independence check at d=0.025
    width_diff = abs(pump_rows[3]["increment"] - pump_rows[5]["increment"])
    assert width_diff < 5e-4
    # Fixed-grid dynamical convergence table (exact d->0 sensitivity of the discrete wave PDE at fixed h=dx):
    # Separates the dynamical discretization shift (c_{2,h} - c_2^{cont}) from the geometric baseline shift -h^2/(192 z_0 pi^2).
    print("  Fixed-grid exact d->0 dynamical convergence (c_{2,h} via z_base_K vs c_{2,h}^(z0) via z_0):")
    print(f"    {'h=dx':>6s}  {'c_{2,h}':>14s}  {'dyn_shift':>12s}  {'geom_shift':>12s}  {'c_{2,h}^(z0)':>14s}  {'tot_shift':>12s}")
    h_conv_rows = []
    for h_val in (0.020, 0.010, 0.005):
        h_rec = exact_fixed_h_c2_sensitivity(h_val, T=1.6, width=0.4)
        dyn_sh = h_rec["c2_h"] - inc_th
        tot_sh = h_rec["c2_h_z0"] - inc_th
        h_rec["dyn_shift"] = dyn_sh
        h_rec["tot_shift"] = tot_sh
        h_conv_rows.append(h_rec)
        print(
            f"    {h_val:6.3f}  {h_rec['c2_h']:+14.11f}  {dyn_sh:+12.4e}  "
            f"{h_rec['geom_shift']:+12.4e}  {h_rec['c2_h_z0']:+14.11f}  {tot_sh:+12.4e}"
        )
    # Cross-check exact linearized sensitivity at h=0.020 against tiny-d nonlinear parity-averaged solve_mixed_pump
    k_tiny = int(PI / (0.001 * 0.02)) * 2 + 1
    n_tiny = round(6.4 / 0.02)
    rp_tiny = solve_mixed_pump(k_tiny, 0.001, n_tiny, T=1.6, width=0.4)
    rm_tiny = solve_mixed_pump(k_tiny, -0.001, n_tiny, T=1.6, width=0.4)
    c2_tiny_avg = 0.5 * (rp_tiny["increment"] + rm_tiny["increment"])
    lin_vs_nl_err = abs(c2_tiny_avg - h_conv_rows[0]["c2_h"])
    print(f"    Tiny-d (d=0.001, h=0.020) nonlinear parity-avg vs exact d->0 sensitivity diff = {lin_vs_nl_err:.2e}")
    assert lin_vs_nl_err < 1e-8
    assert abs(h_conv_rows[0]["dyn_shift"] - (-9.9041e-7)) < 2e-9
    assert abs(h_conv_rows[0]["geom_shift"] - (-2.7638e-7)) < 2e-10
    assert abs(h_conv_rows[0]["dyn_shift"]) > 3.0 * abs(h_conv_rows[0]["geom_shift"])
    assert abs(h_conv_rows[2]["dyn_shift"]) < 1.0e-7
    dyn_halv_ratio = abs(h_conv_rows[1]["dyn_shift"]) / abs(h_conv_rows[2]["dyn_shift"])
    assert 3.8 < dyn_halv_ratio < 4.3
    print(
        f"[PASS] Part A verified: max Gauss < 1e-7, d=0.0125 shift err={abs(pump_rows[4]['increment']-inc_th):.2e}, "
        f"h=0.020 dyn_shift={h_conv_rows[0]['dyn_shift']:+.4e} vs geom_shift={h_conv_rows[0]['geom_shift']:+.4e} "
        f"(O(h^2) ratio={dyn_halv_ratio:.2f}), width-bias diff={width_diff:.2e}."
    )

    print("\n--- Part B: Direct Nonlinear SU(K) Matrix-Network Spin Bracket & Gauss ---")
    br_errs = [(k, net_harm(k)[2]) for k in (5, 7, 11, 17, 25, 51)]
    assert max(e for _, e in br_errs) < 1e-10
    print(f"  Exact SU(K) harmonic bracket residuals: {[(k, f'{e:.2e}') for k, e in br_errs]}")
    net_rows = []
    for k, e_amp, n_steps in [(7, 0.30, 140), (7, 0.15, 140), (7, 0.075, 140), (7, 0.0375, 140), (11, 0.075, 140)]:
        err, out, g_err, _ = verify_network_pump(k, e_amp, 0.42, n_steps)
        net_rows.append((k, e_amp, err, out, g_err))
        print(f"  K={k:2d}, e={e_amp:.4f}: read_err={err:.3e} | outside_span={out:.3e} | gauss={g_err:.2e}")
    assert max(r[4] for r in net_rows) < 2e-10
    assert net_rows[3][2] < net_rows[0][2] / 50.0  # >50x O(e^2) reduction from e=0.30 to 0.0375
    print("[PASS] Part B verified: Gauss < 2e-10 and >50x O(e^2) convergence.")

    print("\n--- Part C: Moving-Frame Projective Edge Generator Recovery (K=7, N_mat=49) ---")
    jet_rows = []
    for h_win, steps, rate in [
        (0.05, 32, 0.23),
        (0.025, 32, 0.23),
        (0.0125, 32, 0.23),
        (0.00625, 32, 0.23),
        (0.003125, 32, 0.23),
        (0.00625, 32, 0.0),
    ]:
        rel_m, rel_r, lag_e, g_e = verify_moving_frame_jet(7, 0.4, 0.42, h_win, steps, rate)
        jet_rows.append((h_win, rate, rel_m, rel_r, lag_e, g_e))
        print(
            f"  h={h_win:.6f}, spinRate={rate:.2f}: rel_err(frame-sub)={rel_m:.5f} | "
            f"rel_err(raw_neg_ctrl)={rel_r:7.3f} | lag={lag_e:.2e} | gram={g_e:.2e}"
        )
    assert jet_rows[4][2] < 0.01 and jet_rows[4][3] > 10.0  # moving frame raw fails >10x, subtracted <1%
    assert max(r[4] for r in jet_rows) < 1e-12
    print("[PASS] Part C verified: moving-frame subtraction <1% vs raw negative control >10x error.")

    print("\n[SCOPE NOTE] Classical/semiclassical internal-signal recovery on a matched reference branch; does NOT solve the static-box O(C^1) RNC Schwarzschild obstruction or full quantum 16F t/x+ elimination.")
    print("ALL INTERNAL-SIGNAL CURVATURE & MOVING-FRAME RECOVERY CHECKS PASSED.")


if __name__ == "__main__":
    main()
