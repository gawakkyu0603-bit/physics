"""Algebraic interface checks and an independent numerical search at (2,6)."""

from fractions import Fraction
from itertools import combinations

import numpy as np
from scipy.optimize import least_squares


def rational_rank(rows):
    mat = [[Fraction(x) for x in row] for row in rows]
    rank = 0
    for col in range(len(mat[0])):
        pivot = next((j for j in range(rank, len(mat)) if mat[j][col]), None)
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        for j in range(rank + 1, len(mat)):
            ratio = mat[j][col] / mat[rank][col]
            mat[j] = [a - ratio * b for a, b in zip(mat[j], mat[rank])]
        rank += 1
    return rank


def extremal_labels(e):
    unit = np.eye(e, dtype=complex)
    labels = [np.zeros(e)] + list(unit)
    for i, j in combinations(range(e), 2):
        labels.extend([unit[i] + unit[j], unit[i] + 1j * unit[j]])
    rows = []
    for v in labels:
        gram = np.outer(v, v.conj())
        row = [1] + [int(gram[i, i].real) for i in range(e)]
        for i, j in combinations(range(e), 2):
            row.extend([int(gram[i, j].real), int(gram[i, j].imag)])
        rows.append(row)
    return rational_rank(rows)


def test_real_boundary():
    # Exact real symmetric product coordinates and the final skew block.
    j = np.array([[0, -1], [1, 0]], dtype=int)
    a = np.diag([0, 1, 0, 1, 1])
    b = np.diag([0, 0, 1, 1, 1])
    b[3:, 3:] += j
    products = [np.eye(5, dtype=int), a.T @ a, b.T @ b, a.T @ b + b.T @ a]
    blocks = [[int(p[i, i]) for p in products] for i in range(4)]
    assert rational_rank(blocks) == 4
    assert np.array_equal(a.T @ b - b.T @ a, np.pad(2 * j, ((3, 0), (3, 0))))


def dense_example():
    generator = np.random.default_rng(273)

    def integer_matrix(shape):
        return generator.integers(-2, 3, shape) + 1j * generator.integers(-2, 3, shape)

    a, b = integer_matrix((6, 6)), integer_matrix((6, 6))
    cross = a.conj().T @ b
    hermitians = [a.conj().T @ a, b.conj().T @ b, cross + cross.conj().T,
                  (cross - cross.conj().T) / 1j]
    u, v = integer_matrix(6), integer_matrix(6)
    for h in [np.eye(6), *hermitians]:
        # All components are small integers, exactly representable as doubles.
        assert v.conj().T @ h @ u.conj() == (u.T @ h @ v).conjugate()
        first = (u.T @ h @ u.conj() * np.vdot(v, v)
                 - np.vdot(v, h @ v) * np.vdot(u, u))
        second = (np.vdot(v, h @ v) * np.vdot(u, u)
                  - u.T @ h @ u.conj() * np.vdot(v, v))
        assert first.imag == 0 and second == -first
    assert any(np.linalg.norm(h @ hermitians[0] - hermitians[0] @ h) > 1
               for h in hermitians[1:])

    def isometry(params):
        tail = params[:8].reshape(4, 2) + 1j * params[8:].reshape(4, 2)
        q, _ = np.linalg.qr(np.vstack([np.eye(2), tail]))
        return q

    def residual(params):
        q = isometry(params)
        entries = []
        for h in hermitians:
            t = q.conj().T @ h @ q
            entries.extend([(t[0, 0] - t[1, 1]).real, t[0, 1].real, t[0, 1].imag])
        return np.array(entries)

    fit = least_squares(residual, generator.standard_normal(16), max_nfev=1000,
                        ftol=1e-13, xtol=1e-13, gtol=1e-13)
    q = isometry(fit.x)
    worst = 0.0
    for f in (a, b):
        for g in (a, b):
            t = q.conj().T @ (f.conj().T @ g) @ q
            worst = max(worst, np.linalg.norm(t - np.trace(t) * np.eye(2) / 2))
    assert worst < 1e-9
    return worst


if __name__ == "__main__":
    for e in range(1, 9):
        rank = extremal_labels(e)
        assert rank == e**2 + 1
        print(f"e={e}: exact affine label test rank {rank}")
    test_real_boundary()
    print("Real n=5 obstruction: four block indicators and non-scalar skew block.")
    print(f"Dense complex n=6 pair: maximum KL residual {dense_example():.3e}")
