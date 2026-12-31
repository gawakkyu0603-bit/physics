# SPDX-License-Identifier: Apache-2.0
"""Exact finite examples for the disjoint-output arguments in uniform.md and proof.md."""

from fractions import Fraction as Q


def check(truth):
    if not truth:
        raise ArithmeticError("failed exact identity or inequality")


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def mul(a, x):
    return tuple(a * v for v in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def lorentz(v):
    return v[0] >= 0 and v[0] ** 2 >= v[1] ** 2 + v[2] ** 2


def boundary(v):
    return lorentz(v) and v[0] > 0 and v[0] ** 2 == v[1] ** 2 + v[2] ** 2


def edge_value(vertices, i):
    # Consecutive vertices on the parabola, including the closing edge.
    _, a, _ = vertices[i]
    _, b, _ = vertices[(i + 1) % len(vertices)]
    g = (a * b, -(a + b), Q(1))
    if i == len(vertices) - 1:
        g = mul(-1, g)
    M = max(dot(g, x) for x in vertices)
    check(M > 0 and min(dot(g, x) for x in vertices) == 0)
    return mul(1 / M, g)


def polygon(n):
    vertices = [(Q(1), Q(i), Q(i * i)) for i in range(n)]
    unit = (Q(1), Q(0), Q(0))
    H = unit
    x = (Q(1, 2), Q(1, 2), Q(0))
    total = 0
    for i, center in enumerate(vertices):
        e = edge_value(vertices, (i - 1) % n)
        f = edge_value(vertices, i)
        p0 = mul(Q(1, 2), add(center, vertices[(i + 1) % n]))
        r0 = mul(Q(1, 2), add(center, vertices[(i - 1) % n]))
        for z in vertices:
            gap = dot(add(e, f), z) - 1
            if gap <= 0:
                continue
            p = mul(dot(e, z) / dot(e, p0), p0)
            r = mul(dot(f, z) / dot(f, r0), r0)
            q = sub(add(p, r), z)
            m = q[0]
            check(m > 0 and q == mul(m, center))
            check(dot(f, p) == dot(e, r) == dot(e, q) == dot(f, q) == 0)
            a = m - dot(sub(unit, e), p)
            b = m - dot(sub(unit, f), r)
            check(0 < a <= m and 0 < b <= m and a + b - m == gap)
            # Two disjoint extreme rays in the real qubit cone.
            t = gap / (2 * m)
            d = (Q(1, 2), (1 - t * t) / (2 * (1 + t * t)), t / (1 + t * t))
            check(boundary(x) and boundary(d) and x != d)
            check(lorentz(sub(H, x)) and lorentz(sub(H, d)))
            k = (m + abs(a - b)) / max(a, b)
            check(not lorentz(sub(mul(k, H), add(x, d))))
            def image(u):
                return add(add(mul(dot(p, u), x), mul(dot(r, u), d)),
                           mul(dot(q, u), sub(H, add(x, d))))
            # Positivity on every ray of the finite measured effect cone.
            check(all(lorentz(image(edge_value(vertices, j))) for j in range(n)))
            check(image(e) == mul(dot(p, e), x) and image(f) == mul(dot(r, f), d))
            opposite = image(sub(sub(unit, e), f))
            check(opposite == sub(mul(m, H), add(mul(a, x), mul(b, d))))
            check(opposite[0] + opposite[1] < 0 and not lorentz(opposite))
            total += 1
    check(total > 0)
    return total


counts = [polygon(n) for n in range(4, 14)]
print("Parabola polygons, n=4 through 13:", counts)
print("Exact disjoint-output examples:", sum(counts))

cases = 0
for left in range(2, 7):
    for right in range(2, 7):
        for extra in range(3):
            n = left + right + extra
            relation = (1,) * left + (-1,) * right + (0,) * extra
            for seed in range(7):
                weights = tuple(Q(1 + (i * seed) % 5) for i in range(n))
                ii, i = sorted(range(left), key=weights.__getitem__)[:2]
                jj, j = sorted(range(left, left + right), key=weights.__getitem__)[:2]
                def pair(a, b):
                    return tuple(int(h in (a, b)) for h in range(n))
                p, r, q = pair(i, jj), pair(ii, j), pair(ii, jj)
                check(all(dot(relation, g) == 0 for g in (p, r, q)))
                check(min(sub(add(p, r), q)) >= 0)
                e = mul(weights[i] + weights[jj], pair(i, i))
                f = mul(weights[j] + weights[ii], pair(j, j))
                check(min(add(sub(weights, e), mul(weights[jj], relation))) >= 0)
                check(min(sub(sub(weights, f), mul(weights[ii], relation))) >= 0)
                check(dot(p, f) == dot(r, e) == dot(q, e) == dot(q, f) == 0)
                check(dot(p, sub(weights, e)) == dot(r, sub(weights, f)) == 0)
                check(dot(q, weights) > 0)
                cases += 1
print("Single-relation coefficient tests:", cases)
