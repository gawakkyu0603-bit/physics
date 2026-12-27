"""Finite exact checks for PC-91036. Run with Python 3.10+ and assertions enabled."""

from fractions import Fraction as Q
from itertools import combinations
from math import prod


def normalize(values):
    return [Q(v, sum(values)) for v in values]


def span_exp(lam):
    return sum(x ** (len(lam) - 1) / prod(abs(x - y) for y in lam if x != y)
               for x in lam)


def reconstruct(lam, balanced):
    n = len(lam)
    a = [1 / x for x in lam]
    raw = [1 / prod(abs(x - y) for y in a if x != y) for x in a]
    if not balanced:
        raw[0] *= 2
    w = normalize(raw)

    def inner(p, q):
        return sum(x * y * z for x, y, z in zip(w, p, q))

    # Unnormalized orthogonal polynomials avoid irrational square roots.
    basis, norms = [], []
    for k in range(n):
        p = [(-x) ** k for x in a]
        for b, d in zip(basis, norms):
            r = inner(p, b) / d
            p = [x - r * y for x, y in zip(p, b)]
        basis.append(p)
        norms.append(inner(p, p))

    def matrix(nodes):
        return [[inner(p, [x * y for x, y in zip(nodes, q)]) / d
                 for q in basis] for p, d in zip(basis, norms)]

    # Diagonally similar to the symmetric A,T. Products Mij Mji are unchanged.
    A, T = matrix(a), matrix(lam)
    mass = [T[i][i] for i in range(n)]
    assert sum(mass) == 1 and min(mass) > 0
    for i in range(n):
        for j in range(n):
            assert sum(A[i][k] * T[k][j] for k in range(n)) == int(i == j)
            if abs(i - j) > 1:
                assert A[i][j] == 0
            elif abs(i - j) == 1:
                assert A[i][j] < 0
            assert T[i][j] > 0

    # Independent characteristic polynomial evaluation by tridiagonal recurrence.
    for x in a:
        left, right = Q(1), x - A[0][0]
        for i in range(1, n):
            left, right = right, (x - A[i][i])*right - A[i][i-1]*A[i-1][i]*left
        assert right == 0

    def corr2(i, j):
        return T[i][j] * T[j][i] / (mass[i] * mass[j])

    gaps = [corr2(i, i + 1) for i in range(n - 1)]
    assert all(0 < r < 1 for r in gaps)
    for i, j in combinations(range(n), 2):
        assert corr2(i, j) == prod(gaps[i:j])
    exp2 = 1 / prod(gaps)
    if balanced:
        assert exp2 == span_exp(lam) ** 2
        assert mass == mass[::-1] and gaps == gaps[::-1]
    else:
        assert exp2 > span_exp(lam) ** 2


def check_hessian(lam, h):
    assert sum(h) == 0 and any(h)
    n = len(lam)
    for j, x in enumerate(lam):
        u = h[j] / x
        others = [i for i in range(n) if i != j]
        c = [(h[j] - h[i]) / (x - lam[i]) for i in others]
        # Match coefficients through second order of numerator / denominator.
        d1, d2 = sum(c), sum(a * b for a, b in combinations(c, 2))
        first = (n - 1) * u - d1
        second = (n - 1) * (n - 2) * u**2 - 2 * (d2 + d1 * first)
        z = [u - r for r in c]
        s = sum(z)
        squares = sum((v - s*lam[i])**2 for v, i in zip(z, others))
        squares += (1 + 2*x - sum(lam[i]**2 for i in others)) * s**2
        assert second == squares > 0


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    arrays = terms = midpoints = 0
    for n in range(2, 11):
        spectra = [normalize([f(i) for i in range(n, 0, -1)])
                   for f in (lambda i: i, lambda i: i*i + 3, lambda i: 3**i)]
        for lam in spectra:
            for balanced in (False, True):
                reconstruct(lam, balanced)
                arrays += 1
            for i, j in combinations(range(n), 2):
                h = [0] * n
                h[i], h[j] = 1, -1
                check_hessian(lam, h)
                terms += n
            check_hessian(lam, [2*i - n + 1 for i in range(n)])
            terms += n
        for x, y in combinations(spectra, 2):
            m = [(a+b)/2 for a, b in zip(x, y)]
            assert 2 * span_exp(m) < span_exp(x) + span_exp(y)
            midpoints += 1
    print("Exact rational checks passed for 2 <= n <= 10")
    print("Inverse spectral arrays (balanced and perturbed):", arrays)
    print("Directional second derivatives of individual summands:", terms)
    print("Strict midpoint inequalities for exp(minimum span):", midpoints)


if __name__ == "__main__":
    main()
