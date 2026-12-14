"""Independent rational cross-check for the qutrit radius. Standard library only.
Uses a real 32-coordinate adjoint Gram and directly differentiates the two errors.
SPDX-License-Identifier: Apache-2.0
"""
from csv import reader
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O.")

with Path(__file__).with_name("sites.csv").open(encoding="ascii", newline="") as fp:
    sites = [tuple(map(int, row)) for row in list(reader(fp))[1:]]
assert len(sites) == 11
group = [s[0]-1 for s in sites]
weights = [F(s[-1], 121824811) for s in sites]
assert min(weights) > 0
centers = [(x*x+y*y, z*z+t*t, x*z+y*t, x*t-y*z) for _, x,y,z,t,_ in sites]
mean = [sum(w*h[a] for i, w, h in zip(group, weights, centers) if i == 0)
        for a in range(4)]
b = [[v-m for v, m in zip(h, mean)] for h in centers]
for i in range(3):
    part = [s for s in range(11) if group[s] == i]
    assert sum(weights[s] for s in part) == 1
    for a in range(4):
        assert sum(weights[s]*b[s][a] for s in part) == 0


def dot(x, y):
    return sum(a*c for a, c in zip(x, y))


# Real and imaginary components of a 3x3 matrix in adjacent slots.
def herm(*entries):
    u = [0]*18
    for i,j,p,c in entries:
        u[6*i+2*j+p] = c
    return u


def test_basis():
    for i,j in combinations(range(3), 2):
        for p in (0, 1):
            yield herm((i,j,p,1), (j,i,p,(-1)**p))
    for i in (0, 1):
        yield herm((i,i,0,1), (2,2,0,-1))


basis = [(a,u) for u in test_basis() for a in range(4)]
# At each site remove the common square root of the weight from L*Y.
adj = [[[2*v[a]*t for t in u[6*i:6*i+6]] for i,v in zip(group,b)]
       for a,u in basis]


def gram(rows):
    return [[sum(w*dot(s,t) for w,s,t in zip(weights,x,y)) for y in rows] for x in rows]


def lift(h):
    return [[h[a][j]*dot(x,y) for j,y in basis] for a,x in basis]


def positive(m):
    count = 0
    while m:
        pivot = m[0][0]
        assert isinstance(pivot, F) and pivot > 0
        m = [[m[i][j]-m[i][0]*m[0][j]/pivot for j in range(1,len(m))]
             for i in range(1,len(m))]
        count += 1
    assert count == 32


G = gram(adj)


def check(alpha, h):
    positive([[alpha*x-y for x,y in zip(r,s)] for r,s in zip(G,lift(h))])


check(25, [[36*(a == j) for j in range(4)] for a in range(4)])
for v in b:
    check(129, [[x*y for y in v] for x in v])


# Differentiate physical products one real input component at a time.
# Each complex number is an integer pair. As before, restore weights in gram().
def mul(x,y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def conj(x):
    return x[0], -x[1]


def cell(u,i,j):
    return u[6*i+2*j:6*i+2*j+2]


def derivative(a,u,s,j,k,dw):
    _,x,y,z,t,_ = sites[s]
    first, second = (x,y), (z,t)
    i = group[s]
    if a < 2:
        if a != k:
            return 0
        m = mul(conj((first,second)[a]), dw)
        return dot(cell(u,i,j),m) + dot(cell(u,j,i),conj(m))
    if k == 0:
        val = mul(mul(conj(dw),second), cell(u,i,j))
    else:
        val = mul(mul(conj(first),dw), cell(u,j,i))
    return val[a-2]


direct = gram([[[derivative(a,u,s,j,k,dw) for k in range(2)
                 for j in range(3) for dw in ((1,0),(0,1))]
                for s in range(11)] for a,u in basis])
x,y,z,t = mean
H = [[4*x,0,2*z,2*t], [0,4*y,2*z,2*t], [2*z,2*z,x+y,0], [2*t,2*t,0,x+y]]
assert direct == lift(H)
check(F(289,24), H)
print("PASS: 13 full real Gram inequalities, 416 positive rational pivots")
print("PASS: 132 physical directions, 1024 physical Gram entries")
