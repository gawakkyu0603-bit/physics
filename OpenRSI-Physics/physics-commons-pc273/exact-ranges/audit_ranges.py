# SPDX-License-Identifier: Apache-2.0
"""Independent arithmetic audit. No external dependencies. This does not prove the lower bound."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from math import prod


if not __debug__:
    raise RuntimeError("Run without -O.")


def determinant(a):
    """Leibniz expansion to avoid sharing elimination logic with the submission."""
    n = len(a)
    if not all(len(r) == n for r in a):
        raise ValueError("non-square")
    total = F(0)
    for p in permutations(range(n)):
        inv = sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
        total += (-1)**inv * prod(a[k][i] for k, i in enumerate(p))
    return total


def projection(a):
    """Recover columns by replacing one feature column at a time, using Cramer's rule."""
    det = determinant(a)
    assert det != 0
    n = len(a)
    for s in range(n):
        coeff = []
        for j in range(n):
            c = [r[:j] + [int(i == s)] + r[j + 1 :] for i, r in enumerate(a)]
            coeff.append(determinant(c) / det)
        for i, row in enumerate(a):
            assert sum(x * y for x, y in zip(row, coeff)) == int(i == s)
    return det


def label(x, yr, yi, denominator_squared=1, mix=False):
    """Evaluate two Gaussian rational numerators over a common square root."""
    ur, ui, vr, vi, q = x, 0, yr, yi, denominator_squared
    if mix:
        ur, ui, vr, vi, q = x + 2 * yr, 2 * yi, yr - 2 * x, yi, 5 * q
    return [F(z, q) for z in (ur**2 + ui**2, vr**2 + vi**2,
                               ur * vr + ui * vi, ur * vi - ui * vr)]


points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 1)]
assert projection([[F(1)] + label(*p) for p in points]) == 1
for mix in (False, True):
    tp = [label(*p, sum(x*x for x in p), mix) for p in points[1:]]
    assert projection(tp) == F(1, 4)
    # There is only one variable row, [1, c*tp[0]], c=(1+t)^2.
    # Linearity in that row proves the identity for every real c, not just samples.
    other = [[F(1)] + row for row in tp]
    assert determinant([[1, 0, 0, 0, 0]] + other) == F(1, 4)
    assert determinant([[0] + tp[0]] + other) == -F(1, 4)
    for t in [F(1), F(1, 10**6), F(10**6), F(1, 10**30)]:
        c = (1 + t)**2
        rows = [label(1 + t, 0, 0, 1, mix)] + tp
        grams = [x + y for x, y, *_ in rows]
        assert grams == [c, 1, 1, 1, 1]
        assert projection([[1] + row for row in rows]) == (1 - c) / 4
        normalized = [[x / g for x in row] for row, g in zip(rows, grams)]
        assert normalized == [tp[0]] + tp
        if mix:
            assert min(min(row[:2]) for row in rows + normalized) == F(1, 10)
print("Projection certificates, two determinant coefficients and normalized labels verified.")

for k in range(2, 1000):
    for d in (4, 5):
        for r in (2, 1, 0):
            n = k * d - r
            sizes = [k] * (d - r) + [k - 1] * r
            assert sum(sizes) == n and min(sizes) > 0
            assert max(sizes) == k == (n + d - 1) // d
            if k == 3:
                print(f"D={d} n={n} blocks={sizes}")
print("Balanced-block sizes verified, k=2..999.")

cases = 0
for n in range(1, 14):
    for spectrum in combinations_with_replacement([F(1,3), F(1,2), F(1), F(5)], n):
        midpoint = (spectrum[(n - 1)//2] + spectrum[n//2]) / 2
        used = set()
        for i in range((n + 1)//2):
            j = n - 1 - i
            assert not used.intersection({i, j})
            used.update({i, j})
            x, y = spectrum[i], spectrum[j]
            w = F(1) if x == y else (y - midpoint)/(y - x)
            assert 0 <= w <= 1 and w*x + (1 - w)*y == midpoint
        assert len(used) == n
        cases += 1
print(f"Median construction verified on {cases} positive diagonal spectra including ties.")
