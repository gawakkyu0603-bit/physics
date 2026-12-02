"""Reproduce the numerical checks in the PC-268 work log (Python 3, NumPy, SciPy)."""

from math import atanh, cosh, exp, expm1, log, log1p, sqrt

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
from scipy.special import xlogy


def pt(state):
    return state.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)


def binary_h(x):
    return -(xlogy(x, x) + xlogy(1 - x, 1 - x)) / log(2)


def product_bound(p, t):
    q = 1 - p
    k = sqrt(p * q)
    # Use differences from unity to avoid subtracting near-one exponentials.
    denominator = 2 * expm1(t * k) - expm1(-t * p) - expm1(-t * q)
    c = (expm1(2 * t * k) - expm1(-t)) / denominator
    return max(cosh(t * k), c)


def entropy_bounds(state):
    eigen, vectors = eigh(pt(state))
    n = -eigen[0]
    if not 0 < n < 0.5:
        raise ValueError("expected interior entangled state")
    p = np.linalg.svd(vectors[:, 0].reshape(2, 2), compute_uv=False)[0] ** 2
    t = 2 * atanh(2 * n)
    improved = (t * n - log(product_bound(p, t))) / log(2)
    return n, p, 1 - binary_h(0.5 + n), improved


def direct_maximum(p, t):
    # Optimize one spinor's population, then maximize exactly over the other
    # spinor by taking a 2-by-2 largest eigenvalue. Schmidt-basis phases drop out.
    q = 1 - p
    k = sqrt(p * q)
    a, b = exp(-t * p), exp(-t * q)
    c, g = cosh(t * k), np.sinh(t * k)
    def value(x):
        u = x * a + (1 - x) * c
        v = x * c + (1 - x) * b
        return 0.5 * (u + v + np.hypot(u - v, 2 * g * sqrt(x * (1 - x))))
    grid = np.linspace(0, 1, 129)
    values = np.array([value(x) for x in grid])
    best = np.argmax(values)
    lo, hi = grid[max(0, best - 1)], grid[min(len(grid) - 1, best + 1)]
    res = minimize_scalar(lambda x: -value(x), bounds=(lo, hi), method="bounded",
                          options={"xatol": 1e-13})
    return max(values.max(), -res.fun)


def logarithmic_mean_operator(state, observable):
    eig, vectors = eigh(state)
    li, lj = eig[:, None], eig[None, :]
    ratio = np.zeros((4, 4))
    np.divide(li - lj, np.log(li) - np.log(lj), out=ratio, where=li != lj)
    ratio[li == lj] = np.broadcast_to(li, ratio.shape)[li == lj]
    return vectors @ (ratio * (vectors.conj().T @ observable @ vectors)) @ vectors.conj().T


def density_log(state):
    eig, vectors = eigh(state)
    return (vectors * np.log(eig)) @ vectors.conj().T


def exact_comparisons():
    # The 2008 inverse closest-state formula constructs inputs of known E_R.
    rng = np.random.default_rng(268)
    total = 0
    margins, gains = [], []
    while total < 128:
        g = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        r = g @ g.conj().T
        r /= r.trace()
        lam, vectors = eigh(pt(r))
        if lam[0] >= -1e-4:
            continue
        a = 1 / (1 - 4 * lam[0])
        sigma = a * r + (1 - a) * np.eye(4) / 4
        witness = pt(np.outer(vectors[:, 0], vectors[:, 0].conj()))
        direction = logarithmic_mean_operator(sigma, witness)
        scale = 1 / eigh(direction, sigma, eigvals_only=True)[-1]
        rho = sigma - rng.uniform(0.05, 0.95) * scale * direction
        assert eigh(rho, eigvals_only=True)[0] > 0 and abs(rho.trace() - 1) < 1e-12
        exact = np.trace(rho @ (density_log(rho) - density_log(sigma))).real / log(2)
        _, _, base, better = entropy_bounds(rho)
        assert base - 2e-13 <= better <= exact + 2e-13
        margins.append(exact - better)
        gains.append(better - base)
        total += 1
    print("Known exact REE inputs:", total)
    print("Smallest exact-minus-refined gap (bits):", f"{min(margins):.10g}")
    print("Range of refinement gain (bits):", f"{min(gains):.10g}", f"{max(gains):.10g}")


def main():
    tests = []
    for p in (0.5, 0.51, 0.61, 0.75, 0.93, 0.99, 0.999):
        for t in (0.001, 0.1, 0.5, 1.0, 3.0, 7.0, 20.0):
            formula, optimized = product_bound(p, t), direct_maximum(p, t)
            assert formula <= cosh(t / 2) * (1 + 2e-13)
            tests.append(abs(formula / optimized - 1))
    assert max(tests) < 2e-10
    print("Product maxima checked:", len(tests))
    print("Highest relative discrepancy:", f"{max(tests):.10g}")

    even = np.array([1., 0, 0, 1.]) / sqrt(2)
    odd = np.array([1., 0, 0, -1.]) / sqrt(2)
    for f in np.linspace(.501, .999, 25):
        rho = f * np.outer(even, even) + (1 - f) * np.outer(odd, odd)
        n, _, floor, better = entropy_bounds(rho)
        assert abs(n - (f - 0.5)) < 1e-13 and abs(floor - (1 - binary_h(f))) < 1e-12
        assert abs(floor - better) < 1e-12
    print("Saturating Bell mixtures checked: 25")
    r = 2/3
    psi = np.array([0., 1, 1, 0]) / sqrt(2)
    rho = np.diag([1-r, 0., 0., 0.]) + r * np.outer(psi, psi)
    exact = ((1-r) * log1p(-r) - (2-r) * log1p(-r/2)) / log(2)
    n, p, floor, better = entropy_bounds(rho)
    assert floor < better < exact
    print("Horodecki r=2/3, n, p, envelope, refined, exact:",
          *(f"{v:.10f}" for v in (n, p, floor, better, exact)))
    exact_comparisons()


if __name__ == "__main__":
    main()
