"""Exact Tiles support check for one input qutrit and three output qutrits."""

from fractions import Fraction
from itertools import product

rows = [(1, 0, 0), (1, -1, 0), (0, 0, 1), (0, 1, -1), (1, 1, 1)]
cols = [(1, -1, 0), (0, 0, 1), (0, 1, -1), (1, 0, 0), (1, 1, 1)]


def modular_rank(matrix, prime=101):
    pivots = {}
    for original in matrix:
        row = original[:]
        for j in range(len(row)):
            val = row[j] % prime
            if not val:
                continue
            if j not in pivots:
                scale = pow(val, -1, prime)
                pivots[j] = [(scale * x) % prime for x in row]
                break
            row = [(x - val * y) % prime for x, y in zip(row, pivots[j])]
    return len(pivots)


labels = list(product(range(3), repeat=4))
constraint_matrix = []
for site in range(1, 4):
    other = [j for j in range(1, 4) if j != site]
    for a, b in zip(rows, cols):
        for x, y in product(range(3), repeat=2):
            constraint_matrix.append([
                a[slot[0]] * b[slot[site]]
                if slot[other[0]] == x and slot[other[1]] == y else 0
                for slot in labels
            ])
rank = modular_rank(constraint_matrix)
assert rank == len(labels) == 81

def norm_sq(vec):
    return sum(a * a for a in vec)

labels2 = list(product(range(3), repeat=2))
p = {
    (a, b, c, d): int((a, b) == (c, d))
                  - sum(Fraction(u[a] * v[b] * u[c] * v[d],
                                 norm_sq(u) * norm_sq(v)) for u, v in zip(rows, cols))
    for a, b in labels2 for c, d in labels2
}
assert sum(p[a,b,a,b] for a,b in labels2) == 4
for a, b in labels2:
    for c, d in labels2:
        assert p[a,b,c,d] == p[c,b,a,d] == p[a,d,c,b]
        marginal = sum(p[a,b,x,y] * p[c,d,x,y] for x,y in labels2)
        assert marginal == p[a,b,c,d]
print("Tiles: rank over F_101 = 81 of 81 (135 product-contraction rows).")
print("Exact real (2,2) extension: both swaps invariant, all 81 marginal entries checked.")
