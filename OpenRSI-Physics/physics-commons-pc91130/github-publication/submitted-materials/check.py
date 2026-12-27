"""Numerical cross-checks for the uniform half-cell correction.

Run with Python 3, NumPy and SciPy. No external input files are needed.
The assertions are floating-point diagnostics only.
"""

from math import exp, log, log1p, pi, sqrt, expm1

import numpy as np
from scipy.integrate import quad
from scipy.linalg import matmul_toeplitz
from scipy.special import hyp2f1, roots_laguerre, zeta


# Expand log((k+1)/k) as 2 atanh(1/(2k+1)) before summing over k.
LAMBDA = log(8 * pi) + np.euler_gamma - 1 + sum(
    zeta(2 * i + 2, 1.5) / ((2 * i + 1) * 2 ** (2 * i + 1))
    for i in range(22)
)


def laws(d):
    root = sqrt(d)
    C = 4 / (3 * pi) * hyp2f1(1.5, -0.5, 2.5, d)
    A = 2 * np.arcsin(root) / (pi**3 * root)
    B = A * (LAMBDA - log(d)) - 2 * sqrt(1 - d) / pi**3 * (log1p(-d) - log(d))
    return C, A, B


def dense_test(N):
    """Solve the original sampled ramp system and the dual simultaneously."""
    j = np.arange(N, dtype=float)
    d = np.array([0.25, 0.5, (sqrt(N) + 0.37) / N, 1.25 / N])
    p = N * d
    x = (j[:, None] + 0.5) / N
    f = (np.maximum(x - 1 + d, 0) - np.maximum(d - x, 0)) / d**2
    diff = j[:, None] - j
    np.fill_diagonal(diff, np.inf)
    H = 1.0 / diff
    sol = np.linalg.solve(H, np.column_stack((np.ones(N), f)))
    u = sol[:, 0]
    actual = np.mean(sol[:, 1:], axis=0) * np.sqrt(d)
    dual = -(u @ f) * np.sqrt(d) / N
    assert np.max(abs(actual - dual)) < 2e-9
    values = []
    for q, z, mass in zip(p, d, actual):
        C, A, B = laws(z)
        wave = -0.5 * (-1) ** int(q) * abs(q - round(q))
        scaled = sqrt(q) * (q * (mass - C) - A * log(q) - B)
        err = abs(scaled - wave) * sqrt(q) / log(2 * q)**2
        assert err < 0.2
        values.append(scaled)
    return values[0], values[1]


def profiles(n):
    """Compute W and Z from SA's generating function and equation (6)."""
    nodes, weights = roots_laguerre(96)
    k = np.arange(1, n, dtype=float)
    d = (weights[:, None] / ((pi * k)**2 + nodes[:, None]**2)).sum(axis=0)
    # D(0) follows from integrating log(1-exp(-s))/(pi^2+s^2).
    d0 = quad(lambda s: log(-expm1(-s)) / (pi**2 + s*s),
              0, np.inf, epsabs=1e-14, epsrel=1e-13)[0]
    a = np.empty(n)
    a[0] = exp(-d0)
    kd = k * d
    for i in range(1, n):
        a[i] = -(kd[:i] @ a[i - 1::-1]) / i
    b = np.r_[1.0, np.cumprod(1 - 0.5 / k)]
    base = np.convolve(a, b)[:n] / sqrt(pi)
    signs = (-1.0) ** np.arange(n)
    W = np.cumsum(signs * base) * signs
    Z = np.cumsum(W) - W / 2
    assert abs(np.sum(Z) - ((n - 0.5 - np.arange(n)) @ W)) < 1e-7
    return W, Z


def residual(N, W, Z, improved):
    """Return the first-half absolute residual of (10), or SA's trial."""
    j = np.arange(N)
    t = j + 0.5
    x = t / N
    L = LAMBDA + log(N)
    al, be = (-0.75, (L + 1) / pi**2) if improved else (0.0, 0.0)
    S0 = 1 / (2 * pi * np.sqrt(t))
    S = S0 - (LAMBDA + np.log(t)) / (4 * pi**3 * t**1.5)
    derivative = np.sqrt(t)/pi + (LAMBDA + np.log(t) + 2)/(2*pi**3*np.sqrt(t))
    U = ((0.5 - x) / (pi * np.sqrt(x * (1 - x)))
         + (np.log((1 - x) / x) + 2 * L * (x - 0.5))
         / (4 * pi**3 * N * (x * (1 - x))**1.5))
    signs = (-1.0)**j
    Ws = W[:N] - signs/2
    term = (sqrt(N) * (Ws - S)
            + (al * (Z[:N] - derivative) + be * (Ws - S0)) / sqrt(N))
    v = U + term - term[::-1] + 0.5 * (sqrt(N) + be/sqrt(N)) * signs
    col = np.r_[0.0, 1 / j[1:]]
    r = matmul_toeplitz((col, -col), v) - 1
    assert np.max(abs(r - r[::-1])) < 1e-8
    return np.sum(abs(r[:N//2]))


def main():
    print(f"Lambda = {LAMBDA:.13f}")
    print("N     scaled remainders at 1/4 and 1/2")
    for n in [128, 512, 2048]:
        for shift in [2, 6]:
            first, second = dense_test(n + shift)
            print(f"{n + shift:4d} {first: .9f}  {second: .9f}")
            if n == 2048:
                assert abs(first - (-0.25 if shift == 2 else 0.25)) < 0.03
    W, Z = profiles(8192)
    print("N     old residual   new residual   new times N/log(eN)^2")
    for n in [64, 128, 256, 512, 1024, 2048, 4096, 8192]:
        old = residual(n, W, Z, False)
        new = residual(n, W, Z, True)
        print(f"{n:4d}  {old: .7e}  {new: .7e}  {new*n/(1 + log(n))**2:.8f}")
        assert new < old
        assert new * n / (1 + log(n))**2 < 0.1


if __name__ == "__main__":
    main()
