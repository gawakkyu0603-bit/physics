# SPDX-License-Identifier: Apache-2.0
"""Independent exact checks for the weighted Werner-product estimate."""

from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, prod
from random import Random


def require(ok):
    if not ok:
        raise ArithmeticError("failed rational identity")


def cycles(p):
    left = set(range(4))
    n = 0
    while left:
        i = min(left)
        n += 1
        while i in left:
            left.remove(i)
            i = p[i]
    return n


for p in permutations(range(4)):
    b = sum(cycles(tuple((x + t) % 4 for x in p)) for t in (1, -1))
    require(b + 2 * max(0, cycles(p) - 2) <= 6)
print("Wick exponent comparisons through r=d^2", 24)

# Explicit rational envelopes for e and exp(28) and the joint failure bound.
lower_e = sum(F(1, factorial(i)) for i in range(9))
upper_e = lower_e + F(1, factorial(8) * 8)
require(upper_e < F(25, 9) and lower_e > F(8, 3))
require(33**8 < lower_e**28)
require(8 / (lower_e**24 - 1) < F(1, 8))
require(F(5, 6)**9 + F(3, 4)**9 + F(1, 4) + F(1, 8) < 1)
require(8**2 * 96 < 80**2)
require(F(8, 3)*16 <= 48 and F(8, 3)*144 <= 432)
C = 2**14
require(48**2 * F(2, C) < (1 - F(864, C))**2)
require(640**2 * (C + 1) < 100000**2)
print("simultaneous failure bound and witness constants OK")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def partial_swap_trace(mask, indices, A, B):
    v = 0
    for x, y in product(indices, repeat=2):
        a = tuple(y[j] if z else x[j] for j, z in enumerate(mask))
        b = tuple(x[j] if z else y[j] for j, z in enumerate(mask))
        v += dot(A[a], A[x]) * dot(B[b], B[y])
    return v


def trace(terms, swap_trace):
    return sum(prod(terms[i][z] for i, z in enumerate(mask)) * q
               for mask, q in swap_trace.items())


def terms(s, t):
    a = max(F(0), (s * t - 1) / (s - 1))
    u = min(t, F(1, s))
    p = max(F(0), (s * t - 1) / (s - t))
    ratio = (1 + 3 * p) / (1 + p)
    require(1 + 2 * a / (1 + t) == ratio)
    require((1 - a) * u + a == t)
    require(ratio <= F(5, 3))
    for sigma in (-1, 1):
        require(1 - sigma*t + a*(1 - sigma) <= ratio*(1 - sigma*t))
    return ((1 - a, -(1 - a)*u), (a, -a)), ratio


for s in range(2, 100):
    for m in range(51):
        terms(s, F(m, 100))
print("one-factor rational parameters", 98 * 51)

rng = Random(91613)
pairs = branches = 0
for dims in ((2,), (3,), (4,), (3, 4), (2, 3, 4), (3, 3, 3)):
    indices = list(product(*(range(s) for s in dims)))
    masks = list(product((0, 1), repeat=len(dims)))
    for trial in range(7):
        # Joint random rectangular filters, including rank-deficient maps.
        A = {x: [rng.randint(-2, 2) for _ in range(1+trial % 3)] for x in indices}
        B = {x: [rng.randint(-2, 2) for _ in range(1+trial % 5)] for x in indices}
        ts = [rng.choice((F(0), F(1, s), F(2, 5), F(1, 2))) for s in dims]
        if trial == 0:
            ts = [F(1, 2)] * len(dims)
        dictionaries = [terms(s, t) for s, t in zip(dims, ts)]
        Q = {mask: partial_swap_trace(mask, indices, A, B) for mask in masks}
        mass = trace([(1, -t) for t in ts], Q)
        pieces = {mask: trace([dictionaries[i][0][z] for i, z in enumerate(mask)], Q)
                  for mask in masks}
        require(all(z >= 0 for z in pieces.values()))
        require(sum(pieces.values()) == mass)
        weighted = sum(2**sum(mask)*z for mask, z in pieces.items())
        require(weighted <= mass * prod(item[1] for item in dictionaries))
        pairs += 1
        branches += len(pieces)
print("joint filter pairs", pairs)
print("trace-weighted branches", branches)
