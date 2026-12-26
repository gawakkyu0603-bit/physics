"""Finite algebraic and numerical controls for PC-90979. Run with Python, NumPy and SciPy."""
from collections import Counter
from itertools import product
from math import cos, pi

import numpy as np
from scipy.integrate import quad


rng = np.random.default_rng(90979)
counts = Counter()


def test(label, x, y, tol=2e-9):
    if not np.allclose(x, y, rtol=tol, atol=tol):
        raise AssertionError((label, x, y))
    counts[label] += 1


def matrix(n, edges, w):
    a = np.diag((rng.random(n) - 0.5 + 1j * (rng.random(n) - 0.5)) * w - (0.3 - 0.2j))
    for i, j in edges:
        a[i, j] = np.exp(2j * pi * rng.random())
        a[j, i] = a[i, j].conjugate()
    return a


def schur(a, ports):
    outside = sorted(set(range(len(a))) - set(ports))
    return a[np.ix_(ports, ports)] - a[np.ix_(ports, outside)] @ np.linalg.solve(
        a[np.ix_(outside, outside)], a[np.ix_(outside, ports)]
    )


def minor(a, rows, cols):
    return np.linalg.det(a[np.ix_(rows, cols)])


def chain(n, w):
    # Sites 0,...,n+1 are on the backbone. Each edge has a fresh third site.
    edges = [(j, j + 1) for j in range(n + 1)]
    for j in range(n + 1):
        edges.extend([(j, n + 2 + j), (j + 1, n + 2 + j)])
    a = matrix(2 * n + 3, edges, w)
    k = schur(a, list(range(n + 2)))
    b, c = np.diag(k, 1), np.diag(k, -1)
    lam = b[1:-1] * c[1:-1]
    x = np.diag(k)[1:-1].copy()
    for j in range(1, n):
        x[j] -= lam[j - 1] / x[j - 1]
    target = schur(a, [0, n + 1])
    test("pivot determinant", np.prod(x), np.linalg.det(k[1:-1, 1:-1]))
    test("forward cofactor", target[0, 1], (-1) ** n * np.prod(b) / np.prod(x))
    test("reverse cofactor", target[1, 0], (-1) ** n * np.prod(c) / np.prod(x))
    test("transposition", schur(a.T, [0, n + 1]), target.T)
    if n:
        z = np.prod(abs(lam) ** 0.5) / abs(np.prod(x))
        d = np.log(abs(b[1:-1]) / abs(c[1:-1])).sum()
        test("magnetic ratio decomposition", abs(target[0, 1]), abs(b[0] * b[-1]) * z * np.exp(d / 2))
        left = k[0, 0] - b[0] * c[0] * np.linalg.inv(k[1:-1, 1:-1])[0, 0]
        test("endpoint correction", target[0, 0], left)


def branch(w):
    # A central six-port cycle, a triangle on each port and one attached leaf.
    edges = [(i, (i + 1) % 6) for i in range(6)]
    for i in range(6):
        edges += [(i, i + 6), (i, i + 12), (i + 6, i + 12), (i, i + 18)]
    a = matrix(24, edges, w)
    ports = list(range(12))
    full = schur(a, ports)
    assembled = a[:12, :12].copy()
    for i in range(12, 24):
        assembled -= np.outer(a[:12, i], a[i, :12]) / a[i, i]
    test("branch Schur addition", full, assembled)
    g = np.linalg.inv(a)
    test("retained inverse", np.linalg.inv(full), g[:12, :12])
    for k in (1, 3, 7, 12):
        rows = sorted(rng.choice(ports, k, replace=False))
        cols = sorted(rng.choice(ports, k, replace=False))
        pc = sorted(set(ports) - set(cols))
        pr = sorted(set(ports) - set(rows))
        test("complementary minor", minor(g, rows, cols),
             (-1) ** int(sum(rows) + sum(cols)) * minor(full, pc, pr) / np.linalg.det(full))
    p = 31 / 20
    sv = np.linalg.svd(a, compute_uv=False)
    if sum(sv ** -p) > sum(np.linalg.norm(g, axis=1) ** p) * (1 + 1e-10):
        raise AssertionError("row-norm trace inequality")
    counts["row-norm trace inequality"] += 1
    # Average all 4^5 choices of incident fourth roots, at fixed cavity matrix.
    reduced = np.linalg.inv(a[1:, 1:])
    row = reduced[np.flatnonzero(a[0, 1:])]
    phases = np.array(list(product([1, -1, 1j, -1j], repeat=len(row))))
    norms = np.linalg.norm(phases @ row, axis=1) ** 2
    test("phase cancellation", norms.mean(), np.linalg.norm(row) ** 2)
    if ((1 + norms) ** (p / 2)).mean() > (1 + sum(np.linalg.norm(row, axis=1) ** p)) * (1 + 1e-10):
        raise AssertionError("phase Jensen inequality")
    counts["phase Jensen inequality"] += 1


def inversion():
    x, lam = rng.normal(size=2) + 1j * rng.normal(size=2)
    y = -lam / x
    test("inversion involution", -lam / y, x)
    # Real Jacobian computed by central differences in the two plane coordinates.
    step = 1e-5 * abs(x)
    dx, dy = [(-lam / (x + h) + lam / (x - h)) / (2 * step) for h in (step, 1j * step)]
    jac = (dx.conjugate() * dy).imag
    test("inversion Jacobian", jac, abs(lam) ** 2 / abs(x) ** 4)
    test("weighted pushforward", abs(lam) / abs(x) ** 2 / jac, abs(lam) / abs(y) ** 2)


def threshold():
    p = 31 / 20
    r = 2 - p
    value = 8 * 2 ** (-r) / r * quad(lambda t: cos(t) ** (-r), 0, pi / 4, epsabs=1e-12)[0]
    # Independent square calculation on 0 <= y <= x <= 1/2 with y = t*x.
    second = 8 * 2 ** (-r) / r * quad(lambda t: (1 + t * t) ** (-p / 2), 0, 1, epsabs=1e-12)[0]
    test("square negative moment", value, second, 1e-12)
    width = (7 * value) ** (1 / p)
    test("width", width, 16.24370038405629, 1e-12)
    assert 7 * value < 16.25 ** p
    print(f"p={p:.2f} d_p={value:.10f} sufficient width W>{width:.10f} (rounded)")
    print(f"At W=16.25 the ratio 7*b_p is {7 * value / 16.25 ** p:.10f}.")


if __name__ == "__main__":
    for w in (0.1, 1, 6, 16.25):
        for n in (0, 1, 2, 3, 5, 9, 16):
            for _ in range(4):
                chain(n, w)
        for _ in range(6):
            branch(w)
    for _ in range(100):
        inversion()
    threshold()
    for name, count in sorted(counts.items()):
        print(f"PASS {count:3d}  {name}")
    print(f"PASS {sum(counts.values())} finite controls. These checks do not prove the uniform estimates.")
