"""Endpoint and margin checks for check.py. Run with assertions enabled."""
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import ceil, floor

from check import arb, ctx, P, C, S, build, lower_min, upper_max, horner_step


def horner_endpoints():
    # [1,2] times [0,1/4] must retain its upper endpoint 1/2.
    assert horner_step(S, 2*S, 0, S//4, 0) == (0, S//2)
    # Include zero, signed nonmultiples of S, point intervals and exact products.
    data = (-2*S-1, -S, -1, 0, 1, S, 2*S+1)
    factors = (-S//4, -S//7, -1, 0, 1, S//7, S//4)
    cases = 0
    for (lo, hi), (a, b), k in product(combinations_with_replacement(data, 2),
                                       combinations_with_replacement(factors, 2),
                                       (-S-1, 0, S+1)):
        corners = [k + Fraction(x*y, S) for x in (lo, hi) for y in (a, b)]
        assert horner_step(lo, hi, a, b, k) == (floor(min(corners)), ceil(max(corners)))
        cases += 1
    print("Horner endpoint checks against exact fractions", cases)


def overlapping_balls():
    a, b = arb(3/16, 1/16), arb(1/8, 1/16)
    assert a.overlaps(b) and b.lower() < a.lower() and b.upper() < a.upper()
    for x, y in [(a, b), (b, a)]:
        assert lower_min(x, y) == b.lower()
        assert upper_max(x, y) == a.upper()
    print("overlapping balls: both orders passed")


def mesh():
    nodes = overlaps = 0
    for j, cell in enumerate(build()):
        u = [row[1] for row in cell]
        assert u[0].contains(-P/2 if j else arb(0)) and u[-1].contains(P/2)
        assert all(a < b for a, b in zip(u, u[1:]))
        for i, row in enumerate(cell):
            left = u[i] - u[i-1] if i else arb(0)
            right = u[i+1] - u[i] if i+1 < len(u) else arb(0)
            nodes += 1
            overlaps += left.overlaps(right)
            for length in (left, right):
                assert arb(row[-1]) > S * length**2 / 4
    print("mesh nodes", nodes, "overlapping adjacent lengths", overlaps)


def margins():
    ctx.prec = 120
    gaps = {}
    overlaps = 0
    for n in range(16, 80):
        e = arb(n+1)/4
        m = ref = arb(1)
        for j in range(320):
            x, y = arb(j)/200, arb(j+1)/200
            q = (1-x.cos()+(-e*y).exp())/(1+y*y/3)
            overlaps += ref.overlaps(q)
            ref = ref.min(q)  # Arb's interval minimum
            m = lower_min(m, q)
        assert 0 < m < arb('.24') and m <= ref.lower()
        gaps[n] = n*m*(1-arb('.51')*m)/(4*C) - 1
        assert gaps[n] > arb('.05527')
    assert all(gaps[79] < gaps[n] for n in range(16, 79))
    assert arb('.0552768170') < gaps[79] < arb('.0552768171')
    print("narrow bins", len(gaps), "overlaps with running minimum", overlaps)
    print("smallest relative margin: n = 79, 0.0552768170 < margin < 0.0552768171")


if __name__ == '__main__':
    horner_endpoints()
    overlapping_balls()
    mesh()
    margins()
