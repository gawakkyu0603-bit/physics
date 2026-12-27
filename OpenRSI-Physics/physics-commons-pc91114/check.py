"""Exact checks of the finite geometry in proof.md. Python 3.9+."""
from fractions import Fraction as Q
from itertools import accumulate
from collections import Counter

one = Q(1)
quarter = one / 4
half = one / 2


def require(ok):
    if not ok:
        raise ArithmeticError("a geometry check failed")


def boundaries(lengths):
    require(sum(lengths) == 1)
    return [Q(0), *accumulate(lengths)]


def primitive(x, breaks):
    x %= 1
    return sum((-1)**i * (min(x, right) - min(x, left))
               for i, (left, right) in enumerate(zip(breaks, breaks[1:])))


def chord(s, h, breaks):
    return primitive(s + h, breaks) - primitive(s, breaks)


def roots(h, breaks):
    # The chord integral is linear between these exact breakpoints.
    cuts = sorted(set(breaks) | {(x - h) % 1 for x in breaks})
    values = [chord(x, h, breaks) for x in cuts]
    out = set()
    for l, r, u, v in zip(cuts, cuts[1:], values, values[1:]):
        require(u != 0 or v != 0)
        if u == 0:
            out.add(l)
        if u * v < 0:
            out.add(l - u * (r-l) / (v-u))
    return out


def tiling(lengths, radii):
    switches = boundaries(lengths)[:-1]
    require(len(switches) == len(radii))
    for i, radius in enumerate(radii):
        require(0 <= radius <= min(lengths[i-1], lengths[i]))
        require(radius + radii[i-1] == lengths[i-1])
    return Counter(r for r in radii if r)


def run():
    quarters = (quarter,) * 4
    opposite = tiling(quarters, (0, quarter, 0, quarter))
    require(tiling((half, half), (quarter, quarter)) == opposite)
    n = np = nr = 0
    for den in (16, 28, 40, 64, 100, 144):
        e = one / (16*den)
        for i in range(1, den//4):
            a = Q(i, den)
            c = half-a
            # The two-copy tiling when b is a quarter.
            complementary = tiling(quarters, (a, quarter-a, a, quarter-a))
            tie = tiling((a, quarter, c, quarter), (0, a, quarter-a, quarter))
            require(opposite + complementary == tie + tie)
            np += 1
            for j in range(i, den//4+1):
                b = Q(j, den)
                d = half-b
                jumps = boundaries((c, b, a, d))
                # A piecewise affine test of all h between e and 1-e.
                for h in (e, *jumps[1:-1], 1-e):
                    require(chord(Q(0), h, jumps) >= e)
                    require(chord(1-h, h, jumps) <= -e)
                n += 1
                if b < quarter:
                    h = half - 2*e
                    s1, s2 = (1-h)/2, 1-h/2
                    require(0 < s1 < 1-h < s2 < 1)
                    require(roots(h, jumps) == {s1, s2})
                    nr += 1
    # Sample constants for the length increments in Section 4.
    require(Q(160, 4) < Q(240, 2))
    require(30 * Q(1, 240) == Q(1, 8))
    require(80 * 480 * Q(1, 10**6) < Q(1, 8))
    print(f"PASS. Primitive tests {n}, paired tilings {np}, two-root tests {nr}.")


if __name__ == "__main__":
    run()
