# SPDX-License-Identifier: Apache-2.0
"""Finite checks for the Gaussian Werner-cone witness review, Python 3."""
from collections import Counter
from itertools import permutations, product
from random import Random


def require(condition):
    if not condition:
        raise ArithmeticError("verification failed")


def cycles(p):
    unseen = set(range(4))
    count = 0
    while unseen:
        count += 1
        i = min(unseen)
        while i in unseen:
            unseen.remove(i)
            i = p[i]
    return count


dist = Counter()
for p in permutations(range(4)):
    a = cycles(p)
    b = sum(cycles(tuple((i + t) % 4 for i in p)) for t in (-1, 1))
    dist[a, b] += 1
    require(b + max(0, a - 2) <= 6)
print("Wick cycle exponents and multiplicities", sorted(dist.items()))

# Check the complex filter identity in two independent ways. Bounded
# Gaussian-integer inputs keep all operations exact in binary64 here.
dims = (2, 3, 2)
d = 3
idx = list(product(*(range(n) for n in dims)))
rng = Random(91613)


def col():
    return [complex(rng.randrange(-2, 3), rng.randrange(-2, 3))
            for i in range(d)]


def matrix():
    return [[0j] * (d * d) for _ in range(d * d)]


def outer_add(H, v, w):
    for i, x in enumerate(v):
        for j, y in enumerate(w):
            H[i][j] += x * y.conjugate()


def tensor(v, w):
    return [x * y for x in v for y in w]


def pt(H):
    return [[H[(i // d) * d + j % d][(j // d) * d + i % d]
             for j in range(d * d)] for i in range(d * d)]


def trace_pair(H, K):
    return sum(H[i][j] * K[j][i] for i in range(d * d) for j in range(d * d))


def trace(H):
    return sum(H[i][i] for i in range(d * d))


def col_norm(v):
    return sum((x.conjugate() * x).real for x in v)


def pair_index(mask, x, y):
    return tuple(b if bit else a for bit, a, b in zip(mask, x, y))


filters, terms = 0, 0
for _ in range(10):
    A = {x: col() for x in idx}
    B = {x: col() for x in idx}
    Q = sum(col_norm(a) for a in A.values()) * sum(col_norm(b) for b in B.values())
    P = matrix()
    for _ in range(d):
        g = sum([col() for _ in range(d)], [])
        outer_add(P, g, g)
    R = pt(P)
    # Use each column's squared Euclidean norm as a simple product bound.
    cap = trace(P).real
    for mask in product((0, 1), repeat=len(dims)):
        filtered = matrix()
        vectors = {}
        for x in idx:
            for y in idx:
                xp, yp = pair_index(mask, x, y), pair_index(mask, y, x)
                outer_add(filtered, tensor(A[x], B[y]), tensor(A[xp], B[yp]))
                if x == xp:
                    # x and y agree on the selected coordinates.
                    key = tuple((i, j) for bit, i, j in zip(mask, x, y) if not bit)
                    h = vectors.setdefault(key, [0j] * (d * d))
                    v = tensor(A[x], [z.conjugate() for z in B[y]])
                    for k in range(d * d):
                        h[k] += v[k]
        partial = matrix()
        for v in vectors.values():
            outer_add(partial, v, v)
        require(partial == pt(filtered))
        require(trace_pair(P, partial) == trace_pair(R, filtered))
        z = trace_pair(R, filtered)
        require(z.imag == 0 and 0 <= z.real <= cap * Q)
        terms += 1
    filters += 1
print("complex Gaussian-integer filter pairs", filters)
print("partial-swap identities and pairings", terms)
