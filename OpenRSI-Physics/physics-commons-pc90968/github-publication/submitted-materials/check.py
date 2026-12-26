"""Exact arithmetic checks for the PC-90968 surface replacement.

Run with python check.py. No third-party packages. Yohtaro Soga.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O so that assertions are enabled.")


def norm2(k):
    # FCC vectors are sqrt(2) times integer triples k.
    return 2 * sum(x * x for x in k)


def sub(i, j):
    return tuple(x - y for x, y in zip(i, j))


def vectors(bound):
    # All nonzero vectors of squared physical length at most bound.
    m = 0
    while 2 * m * m < bound:
        m += 1
    return {k for k in product(range(-m, m + 1), repeat=3)
            if sum(k) % 2 == 0 and 0 < norm2(k) <= bound}


def reached(vertices):
    todo = [min(vertices)]
    found = set()
    while todo:
        k = todo.pop()
        if k not in found:
            found.add(k)
            todo.extend(j for j in vertices if norm2(sub(j, k)) == 4)
    return found


# A sufficient interval for sqrt(3), h, a. Bounds on positive radicals
# are certified by squaring; no binary floating-point arithmetic is used.
lo, hi = F("1.73205"), F("1.73206")
assert lo**2 < 3 < hi**2
hmax, amin = F("1.57"), F("1.63")
assert 1 < 2 * lo - 1 < 2 * hi - 1 < hmax**2
assert amin**2 < F(8, 3)
assert 2 * hi < 4 and 1 + amin > 2
epsilon = F(1, 10**9)
Rmin, smin = 300, 296
inner, outer, chord = F("1.61"), F("1.59"), F(1, 200)
assert Rmin - epsilon - inner > smin
assert Rmin / F(2) > epsilon + inner
assert hmax + 2 * chord + F(2, smin) < outer
assert amin - 4 * chord >= inner
print("Cap margins, lower-layer clearance, upper-layer exclusion: PASS")

near = vectors(16)
contact = vectors(4)
assert len(contact) == 12 and all(norm2(k) == 4 for k in contact)
assert min(9 * norm2(k) for k in contact) == 36  # 3 Lambda
assert 6 - 2 * 2 >= 2 and 4 - 2 >= 2
ring = {k for k in contact if sum(k) == 0}
lower = {k for k in contact if sum(k) < 0}
assert len(ring) == 6 and len(lower) == 3
assert reached(ring) == ring and reached(ring | lower) == ring | lower
assert all(sum(norm2(sub(k, j)) == 4 for j in ring) == 2 for k in ring)
assert all(any(norm2(sub(k, j)) == 4 for j in ring) for k in lower)
print("Retained contact neighborhood: 6-cycle + 3 lower sites, connected")

# n=(1,1,1)/sqrt(3) and v=(1,1,-2)/sqrt(6). The two offsets
# have squared distance 4 from each other. For sum(k)=0 the squared
# distance to one offset is norm2(k) + 2*sqrt(3)*(1-sign*b)
# with b = (k1+k2-2*k3)/3. For non-ring sites also check the
# simpler in-plane bound used in the proof.
assert 1 + 1 + 4 == 6 and 1 + 1 - 2 == 0
plane = {k for k in near if sum(k) == 0}
assert min(norm2(k) for k in plane - ring) == 12 and 12 > (2 + 1)**2
for sign in (-1, 1):
    hits = set()
    dot_counts = Counter()
    for k in plane:
        b = F(k[0] + k[1] - 2 * k[2], 3)
        if k in ring:
            dot_counts[b] += 1
        c = 2 * (1 - sign * b)
        d2_lower = norm2(k) + c * (lo if c >= 0 else hi)
        assert d2_lower >= 4
        if d2_lower == 4:
            assert c == 0 and k in ring
            hits.add(k)
    assert dot_counts == {-1: 2, 0: 2, 1: 2}
    assert len(hits) == 2
    print(f"Offset sign {sign:+d}, exact ring contacts in integer coordinates: {sorted(hits)}")
print(f"All {len(near)} nonzero FCC vectors through distance 4 classified by height")

assert 3**2 > 3 * 2  # |p| > 3 implies max absolute coordinate > sqrt(2)
deltas = vectors(36)
for k in deltas:
    assert min(norm2(sub(k, j)) for j in contact) <= norm2(k) - 4
assert 3 + 6 < Rmin - epsilon
print(f"Inner paths: {len(deltas)} possible nonzero differences through length 6 checked")

# Normalize the cap volume by pi*R^2 and its expected site count by
# Delta*R^2. Here pi/(4*sqrt(2)*Delta) = 3/4.
vol = chord**2 * (inner - outer) / 4
gain = vol * F(3, 4) / 3**3
assert vol == F(1, 8_000_000)
assert gain == F(1, 288_000_000) and gain > 3 * epsilon
print(f"Expected normalized coefficient >= {gain}, required <= {3 * epsilon}")
print("PASS. The tiling average and spanning-tree argument are analytical.")
