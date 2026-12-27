# SPDX-License-Identifier: Apache-2.0
"""Exact checks for PC-91039. Python 3 standard library."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement

# Change coordinates via diag(sqrt(5)/4, sqrt(3)/4) at each point.
p = [(2, 0), (-1, 1), (-1, -1)]
g = [F(5, 16), F(3, 16)]
d = [1, 3]
res = [[F(d[t]*q[t]) for t in range(2)] for q in p]
m = [[F(d[i % 2]*(i == j)) for j in range(6)] for i in range(6)]
for i, j in combinations(range(3), 2):
    v = [p[i][t]-p[j][t] for t in range(2)]
    r2 = sum(g[t]*v[t]**2 for t in range(2))
    for a in range(2):
        res[i][a] -= v[a]/r2
        res[j][a] += v[a]/r2
        for b in range(2):
            w = 2*v[a]*v[b]*g[b]/r2**2 - (a == b)/r2
            for h, k in ((i, i), (j, j), (i, j), (j, i)):
                m[2*h+a][2*k+b] += w*(1 if h == k else -1)
assert all(x == 0 for q in res for x in q)
det = F(1)
for i in range(6):
    pivot = m[i][i]
    assert pivot
    det *= pivot
    for j in range(i+1, 6):
        c = m[j][i]/pivot
        for k in range(i, 6):
            m[j][k] -= c*m[i][k]
assert det == -90
print("Triangle residual zero, determinant", det)

def count(j):
    return 1+j//2

# Enumerate reflection types as unordered pairs (occupancy, pair count).
types = [(j, r) for j in range(41) for r in range(count(j))]
levels = [0]*41
for (i, s), (j, t) in combinations_with_replacement(types, 2):
    if i+j <= 40:
        levels[i+j] += 1
for k in range(1, 41):
    total = sum(count(j)*count(k-j) for j in range((k+1)//2))
    if k % 2 == 0:
        u = count(k//2)
        total += u*(u+1)//2
    assert total == levels[k]
print("Reflection counts checked at levels 1 through 40")
print("First five increments", levels[1:6])
# The extra triangle class breaks short-axis symmetry.
assert [sum(levels[1:i+1])+(i >= 3) for i in range(4)] == [0, 1, 4, 9]
print("With triangle, cumulative through M=3:", [0, 1, 4, 9])
