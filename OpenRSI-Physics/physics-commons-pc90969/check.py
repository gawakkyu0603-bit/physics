"""PC-90969. Exact arithmetic checks, not a search for minimizers.
SPDX-License-Identifier: Apache-2.0
"""
from fractions import Fraction as F

assert __debug__
assert F(128, 2 * 16**2) == F(1, 4)
assert 8 * (16 + F(1, 16)) / F(3, 4) <= 192
assert 32 // 2 + 32 * 12 == 400
tmax = F(2, 10**8 * 4**2)
assert 192 * 32 * 256 * tmax < F(1, 96)
assert F(216, 96) - 3200 * F(2, 10**8) >= 2
assert 10 * 2 >= 4
print("Uniform constants PASS")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def length_matrix(ns, h):
    return [sum((h[j]-h[i]*dot(ns[i], ns[j])) / abs(det(ns[i], ns[j]))
                for j in (i-1, (i+1) % len(h)))
            for i in range(len(h))]


def intersect(n, m, a, b):
    d = det(n, m)
    return ((m[1]*a - n[1]*b)/d, (n[0]*b - m[0]*a)/d)


def by_clipping(ns, h):
    # Compute all feasible intersections directly, then lengths along tangents.
    points = set()
    for i, n in enumerate(ns):
        for j in range(i):
            if det(n, ns[j]):
                v = intersect(n, ns[j], h[i], h[j])
                if all(dot(m, v) <= u for m, u in zip(ns, h)):
                    points.add(v)
    assert len(points) >= 3
    support = [max(dot(n, v) for v in points) for n in ns]
    lengths = []
    for n, u in zip(ns, h):
        x = [det(n, v) for v in points if dot(n, v) == u]
        lengths.append(max(x)-min(x) if x else F(0))
    assert lengths == length_matrix(ns, support)
    return support, lengths


def rotate(n, count):
    x, y = n
    for _ in range(count):
        x, y = -y, x
    return x, y


def trial(mask, delta):
    ns, h, g, q, base = [], [], [], [], []
    for i in range(4):
        for j, (x, y) in enumerate(((5, 0), (4, 3), (3, 4))):
            if j and not (mask & (1 << (2*i+j-1))):
                continue
            ns.append(rotate((F(x, 5), F(y, 5)), i))
            g.append(F(5+i+2*j, 4))
            q.append(F(x+y, 5))
            base.append(q[-1]/2)
            h.append(base[-1] - (delta if j else 0))
    assert all(dot(n, n) == 1 for n in ns)
    original = length_matrix(ns, h)
    assert min(original) > 0
    t = 3*delta
    support, lengths = by_clipping(ns, [u-t for u in h])
    assert support == [a-t*b for a, b in zip(base, q)]
    assert sum(x > 0 for x in lengths) == 4
    assert all(0 <= a-b <= t*(c-1) for a, b, c in zip(base, h, q))
    assert sum(u for u, v in zip(original, lengths) if not v) <= 8*t
    d = length_matrix(ns, g)
    A = 2*sum(s for s, x in zip(g, lengths) if x)
    assert dot(g, length_matrix(ns, q)) == A
    error = dot(d, [a-b for a, b in zip(base, h)])
    assert dot(g, lengths) == dot(g, original)+error-t*A
    v = [1/x for x in g]
    assert all(u*x + y/x >= 0 for u, x, y in zip(length_matrix(ns, v), g, d))
    assert dot(g, length_matrix(ns, v)) >= sum(length_matrix(ns, [F(1)]*len(ns)))


for scale in (100, 10**12):
    for pattern in range(256):
        trial(pattern, F(1, scale))
print("512 rational corner-cut tests PASS (including simultaneous losses)")
print("Analytic proof needed for optimality and all polygons.")
