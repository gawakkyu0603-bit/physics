"""Supplementary numerical diagnostics for higher.md.

Run with Python 3, NumPy and SciPy in the same directory as check.py.
All values here are floating-point tests, without rigorous error bounds.
"""
import sys
sys.dont_write_bytecode = True

from math import asin, log, pi, sqrt
import numpy as np
from scipy.linalg import matmul_toeplitz

from check import laws, profiles, residual, LAMBDA


def multiply(column, row, vector):
    return matmul_toeplitz((column, row), vector)


def dual(N):
    """Implement the staggered Cauchy correction from Zhang and Cui sections 14-15."""
    indices = np.arange(N + 1, dtype=float)
    b = np.r_[1.0, np.cumprod((indices[1:] - 0.5) / indices[1:])]
    residues = b * b[::-1]
    alt = np.where(indices % 2 == 0, 1.0, -1.0)
    half = indices[:-1] + 0.5
    E = -(half * b[:-1]) * (half * b[:-1])[::-1]
    column = np.r_[0, 1 / indices[1:-1]]
    u = np.zeros(N)
    for iteration in range(41):
        r = 1 - multiply(column, -column, u)
        if iteration == 40:
            assert np.max(abs(r)) < 1e-10
            return u
        y = np.r_[0.0, np.cumsum(2 * alt[1:] * r)]
        y -= (residues @ (alt * y)) / b[N//2]
        correction = E * multiply(1/half, 1/(0.5-indices), residues * alt * y)
        u += 0.5 * (correction - correction[::-1])


def J(d):
    return ((0.5-d)/sqrt(1-d) + 2*sqrt(d)*asin(sqrt(d))) / pi**5


def integrated_error(u, d):
    n = len(u)
    p = int(n * d)
    assert p == n*d
    weights = p - np.arange(p) - 0.5
    C, A, B = laws(d)
    value = 2 * np.sum(weights.astype(np.longdouble) * u[:p]) / sqrt(n*p)
    return float(p * (value - p*C - A*log(p) - B))


def augmented_residual(n, W, Z):
    t = np.arange(n) + 0.5
    x = t / n
    r = np.sqrt(x * (1 - x))
    K = LAMBDA + log(n)
    U = ((0.5-x) / (pi*r) + (np.log((1-x)/x)+2*K*(x-0.5))/(4*pi**3*n*r**3))
    alt = np.where(np.arange(n) % 2, -1.0, 1.0)
    S0 = 1/(2*pi*np.sqrt(t))
    S1 = -(LAMBDA + np.log(t))/(4*pi**3*t**1.5)
    P1 = np.sqrt(t)/pi + (LAMBDA+np.log(t)+2)/(2*pi**3*np.sqrt(t))
    beta = (K+1) / pi**2
    one_side = ((n+beta)*(W[:n]-alt/2-S0) - n*S1 - 0.75*(Z[:n]-P1)) / sqrt(n)
    v = U + one_side - one_side[::-1] + (n+beta)*alt/(2*sqrt(n))
    D2 = (6-5*x)/x**2.5
    G = ((1-2*x)*(6-8*r*r)/r**5 - D2 + D2[::-1]) / (32*pi**5)
    v += G*(log(n)/n)**2
    column = np.r_[0, 1/np.arange(1, n)]
    err = multiply(column, -column, v) - 1
    return np.sum(abs(err[:n//2]))


def main():
    W, Z = profiles(8192)
    for n in (128, 512, 2048, 8192):
        prior = residual(n, W, Z, True)
        new = augmented_residual(n, W, Z)
        print(f"N={n}  residual {prior:.8e} -> {new:.8e}")
        assert new < prior
    # At integral p the triangle wave vanishes. If the lower-order terms
    # vary slowly enough, a second difference in log p can expose J.
    widths = [0.5, 0.25, 0.125, 0.0625]
    data = []
    print("Estimated quadratic-log coefficients via second differences")
    for i in range(7, 15):
        n = 2**i
        u = dual(n)
        data.append(np.array([integrated_error(u, d) for d in widths]))
        if i >= 9:
            estimate = (data[-1]-2*data[-2]+data[-3]) / (2*log(2)**2)
            print(n, estimate)
    target = np.array([J(d) for d in widths])
    print("J", target)
    assert max(abs(estimate - target)) < 0.0005


if __name__ == "__main__":
    main()
