"""Finite diagnostics for the one-full-row theorem, equations (4), (5), (8).

Run with Python 3 and NumPy:

    python -B check-mixed.py

The first calculation uses real matrices at separated Schmidt scales. The
second polarizes a real quadratic form on complex matrices, including their
imaginary directions. Neither finite experiment proves a limiting claim.
"""

from itertools import product
from math import sqrt

import numpy as np


EXPONENTS = (1.2, 1.5, 1.8)
B = 0.04
SINGULAR = np.array([sqrt(1 - 2 * B**2), B, B])


def positive_power(matrix, exponent):
    """Spectral power of a real symmetric positive definite matrix."""
    values, basis = np.linalg.eigh(matrix)
    if not np.all(values > 0):
        raise ArithmeticError("expected a positive definite matrix")
    return (basis * values**exponent) @ basis.T


def objective(matrix, p):
    return np.sum(np.linalg.svd(matrix, compute_uv=False)**p)


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12, equal_nan=False)


def projection_test(p, e):
    """Three retained Schmidt blocks and one omitted block at scale e**3."""
    # Three horizontal copies of diag(SINGULAR) in 3 by 9 matrices.
    x = [np.diag(SINGULAR) @ r for r in np.eye(9).reshape(3, 3, 9)]
    h = np.zeros((3, 3, 9))
    h[0, 1, 2] = h[1, 2, 4] = 1
    h[2, 1, 1], h[2, 2, 2] = 1 / sqrt(2), -1 / sqrt(2)
    second = np.eye(6)[:4].reshape(4, 2, 3)

    def combine(blocks):
        return sum(np.kron(block, v) for block, v in zip(blocks, second))

    q = objective(x[0], p)
    if not (p - 1) * B**(p - 2) > q:
        raise ArithmeticError("transverse coefficient test failed")
    s = e**3
    blocks = np.array([
        sqrt(1 - e**2 - e**4 - 3 * s**2) * x[0],
        e * x[1] + s * h[0],
        e**2 * x[2] + s * h[1],
        s * h[2],
    ])
    lam = np.linalg.norm(blocks, axis=(1, 2))
    close(blocks.reshape(4, -1) @ blocks.reshape(4, -1).T, np.diag(lam**2))
    rho = sum(a @ a.T for a in blocks)
    d = positive_power(rho, p / 2 - 1)
    g = np.trace(d @ rho) - q
    if not g > 0:
        raise ArithmeticError("the selected example must have positive marginal gap")
    t = sqrt(g)

    # Whiten, orthogonalize in descending order and restore the common Gram matrix.
    frames, copies = [], []
    for j in range(3):
        m = positive_power(rho, -0.5) @ blocks[j] / lam[j]
        for frame in frames:
            m -= m @ frame.T @ frame
        m = positive_power(m @ m.T, -0.5) @ m
        frames.append(m)
        copies.append(positive_power(rho, 0.5) @ m)

    # Project in the D-weighted metric, then normalize with the ordinary norm.
    coefficients = np.array([
        [np.trace(d @ a @ copy.T) / (q + g) for copy in copies]
        for a in blocks
    ])
    projected = np.einsum("ab,bjk->ajk", coefficients, np.array(copies))
    scale = np.linalg.norm(projected)
    residual = (blocks - projected) / scale
    y, z = combine(projected) / scale, combine(blocks)
    close(y + combine(residual), z / scale)
    close(np.linalg.norm(z), 1)
    for i, left in enumerate(copies):
        for j, right in enumerate(copies):
            close(left @ right.T, (i == j) * rho)
        for remainder in residual:
            close(np.trace(d @ remainder @ left.T), 0)
    if not objective(z, p) >= q - 1e-13:
        raise ArithmeticError("unexpected decrease")
    error = max(
        np.linalg.norm(residual[j] @ x[0].T - blocks[j] @ blocks[0].T) / t
        for j in (1, 2, 3)
    )
    return g / s**2, np.linalg.norm(residual[0]) / t, error


def regular_coefficients(matrix, singular, p):
    """Return A and Re C of Yang and Gour (36), in support-first coordinates."""
    r = len(singular)
    support = matrix[:r, :r]
    x, y = singular[:, None], singular[None, :]
    denominator = np.where(x == y, 1.0, x**2 - y**2)
    g = np.where(x == y, p / 2 * x**(p - 2), (x**p - y**p) / denominator)
    e = np.where(
        x == y,
        (2 - p) / 2 * x**(p - 2),
        (x * y**(p - 1) - y * x**(p - 1)) / denominator,
    )
    extra = (np.sum(abs(matrix[:r, r:])**2 * x**(p - 2))
             + np.sum(abs(matrix[r:, :r])**2 * y**(p - 2)))
    # C uses an ordinary transpose, with no conjugation.
    return np.sum(g * abs(support)**2).real + extra, np.sum(e * support * support.T).real


def curvature_test(p, z):
    """Real polarization on three complex 2 by 3 matrices, dimension 36."""
    first = np.array([sqrt(1 - z), sqrt(z)])
    joint = np.kron(first, SINGULAR)
    q2 = np.sum(SINGULAR**p)
    directions = np.zeros((3, 6, 6))
    directions[0, :3, 3:] = np.diag(SINGULAR)
    directions[1, 1, 2] = directions[2, 2, 1] = 1
    support = [6 * i + j for i in range(2) for j in range(3)]
    rows = support + [i for i in range(12) if i not in support]
    columns = support + [j for j in range(18) if j not in support]

    def difference(vector):
        blocks = (vector[:18] + 1j * vector[18:]).reshape(3, 2, 3)
        w = sum(np.kron(block, v) for block, v in zip(blocks, directions))
        w = w[rows, :][:, columns]
        if not np.linalg.norm(w[6:, 6:]) <= 1e-12:
            raise ArithmeticError("nonzero joint null block")
        a, c = regular_coefficients(w, joint, p)
        return a - c - q2 * sum(regular_coefficients(r, first, p)[0] for r in blocks)

    basis = np.eye(36)
    diagonal = [difference(v) for v in basis]
    form = np.array([
        [(difference(v + w) - diagonal[i] - diagonal[j]) / 2
         for i, v in enumerate(basis)]
        for j, w in enumerate(basis)
    ])
    spectrum = np.linalg.eigvalsh(form)
    # A free complex third column in the first block gives four real directions.
    if not (np.max(abs(spectrum[:4])) < 1e-10 and spectrum[4] > 0.05):
        raise ArithmeticError(spectrum)
    return spectrum[4]


def main():
    print("Projection checks: p, e, g/e^6, ||T_0||/t, scaled (5) error")
    for p in EXPONENTS:
        previous = (np.inf, np.inf)
        for e in (0.16, 0.08, 0.04, 0.02):
            gap, leading, error = projection_test(p, e)
            if not (leading < previous[0] and error < previous[1]):
                raise ArithmeticError("scaled errors failed to decrease")
            previous = leading, error
            print(f"{p:.1f} {e:.2f} {gap:.7g} {leading:.5g} {error:.5g}")
        if not (leading < 1.4e-4 and error < 5.2e-6):
            raise ArithmeticError("final scaled errors exceed diagnostic bounds")
    print("Curvature checks: p, z, nullity, first positive eigenvalue")
    for p, z in product(EXPONENTS, (0.25, 0.5, 0.8)):
        print(f"{p:.1f} {z:.2f} 4 {curvature_test(p, z):.9f}")
    print("PASS: 12 projection cases, 9 curvature cases")


if __name__ == "__main__":
    main()
