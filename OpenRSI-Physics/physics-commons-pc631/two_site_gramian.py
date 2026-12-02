"""Exact stationary moments of the random, signed temperature-response Gramian.

N=2, K=lambda=gamma=1. Pure Python 3. No particle moment closure is used.
"""

from fractions import Fraction as F
from itertools import combinations_with_replacement
from collections import defaultdict


def symmetric_pairs(size):
    return list(combinations_with_replacement(range(size), 2))


def ordered(i, j):
    return (i, j) if i <= j else (j, i)


def solve(rows, rhs):
    """Exact Gaussian elimination with back substitution."""
    n = len(rhs)
    mat = [[F(row.get(j, 0)) for j in range(n)] + [F(y)] for row, y in zip(rows, rhs)]
    for j in range(n):
        pivot = next(k for k in range(j, n) if mat[k][j])
        mat[j], mat[pivot] = mat[pivot], mat[j]
        for k in range(j + 1, n):
            if mat[k][j]:
                ratio = mat[k][j] / mat[j][j]
                for m in range(j, n + 1):
                    mat[k][m] -= ratio * mat[j][m]
    out = [F(0)] * n
    for j in reversed(range(n)):
        out[j] = (mat[j][n] - sum(mat[j][m] * out[m] for m in range(j + 1, n))) / mat[j][j]
    for row, y in zip(rows, rhs):
        assert sum(v * out[k] for k, v in row.items()) == y
    return out


def main():
    # q1,q2,p1,p2. A is the deterministic drift, H the signed bath source.
    A = ((0, 0, 1, 0), (0, 0, 0, 1), (-2, 1, -1, 0), (1, -2, 0, -1))
    swap = (0, 1, 3, 2)
    pairs = symmetric_pairs(4)
    pos = {pair: i for i, pair in enumerate(pairs)}
    H = [2 * ((i == j == 2) - (i == j == 3)) for i, j in pairs]
    drift = []
    jump = []
    for i, j in pairs:
        row = defaultdict(int)
        for k in range(4):
            row[pos[ordered(k, j)]] += A[i][k]
            row[pos[ordered(i, k)]] += A[j][k]
        drift.append(row)
        jump.append(pos[ordered(swap[i], swap[j])])
    rows = [defaultdict(int, row) for row in drift]
    for u, row in enumerate(rows):
        row[jump[u]] += 1
        row[u] -= 1
    first = solve(rows, [-h for h in H])

    products = symmetric_pairs(len(pairs))
    ix = {pair: i for i, pair in enumerate(products)}
    rows, rhs = [], []
    for n, (u, v) in enumerate(products):
        row = defaultdict(int)
        for w in range(len(pairs)):
            row[ix[ordered(v, w)]] += drift[u][w]
            row[ix[ordered(u, w)]] += drift[v][w]
        row[ix[ordered(jump[u], jump[v])]] += 1
        row[n] -= 1
        rows.append(row)
        rhs.append(-H[u] * first[v] - H[v] * first[u])
    second = solve(rows, rhs)

    def functional(l, r):
        weights = defaultdict(int)
        for k, lk in enumerate(l):
            for m, rm in enumerate(r):
                weights[pos[ordered(k, m)]] += lk * rm
        return weights

    def mean(f):
        return sum(w * first[u] for u, w in f.items())

    def cross(f, g):
        return sum(a * b * second[ix[ordered(u, v)]] for u, a in f.items() for v, b in g.items())

    p1, p2 = (0, 0, 1, 0), (0, 0, 0, 1)
    s1, s2 = (-1, 1, 0, 0), (0, -1, 0, 0)
    left, right = (p1, s1), (p2, s2)
    sigma = [functional(f, g) for f in left for g in right]
    local1 = [functional(f, f) for f in left]
    local2 = [functional(g, g) for g in right]
    wick = sum(cross(f, f) for f in sigma) / 2
    trace = sum(cross(f, g) - mean(f) * mean(g) for f in local1 for g in local2) / 4
    wick_unconditional = sum(mean(f)**2 for f in sigma) / 2
    result = wick + trace
    print("Dqq", [first[pos[i]] for i in ((0,0), (0,1), (1,1))])
    print("D_p1p2,p1s2,s1p2,s1s2", *(mean(f) for f in sigma))
    print("a^2 coefficient", F(1,18))
    print("a*d coefficient", -mean(sigma[-1]) / 3)
    print("d^2 conditional Wick contribution", wick)
    print("d^2 conditional-mean covariance contribution", trace)
    print("d^2 full coefficient", result)
    print("d^2 unconditional Wick ansatz", wick_unconditional)
    print("d^2 connected four-point correction", result - wick_unconditional)
    assert mean(sigma[-1]) == F(2, 7) and result != wick_unconditional


if __name__ == "__main__":
    main()
