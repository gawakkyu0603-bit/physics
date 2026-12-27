"""Rational arithmetic checks of geometry margins and rank elimination.

Run with Python 3. These are local checks. The proof gives the incidence
arguments and explains every bounded trimming error independently.
"""

from fractions import Fraction as F
from itertools import product


def q(s):
    return F(str(s))


def geometry():
    eps = F(1, 1000)
    cos_lower = 1 - eps**2 / 2
    # The offset at angles between 60-eps and 120+eps degrees,
    # where eps is subtracted or added in radians.
    assert F(866, 1000) ** 2 < F(3, 4)
    assert q(.866) - eps >= q(.865)
    assert F(1, 2) + eps < q(.502)
    assert 1 - q(.865) + 5 * eps <= q(.14)
    assert q(.14)**2 + q(.99)**2 < 1
    assert 2 * q(.502) - cos_lower < q(.01)
    # Strict inequalities for spans 2 and 3 follow on dividing
    # sin(x) >= x(1-eps^2/6) and 1-cos(x) <= eps*x/2 by x.
    assert q(.866) * (1 - eps**2 / 6) > F(3, 2) * eps / 2
    assert 4 * cos_lower - 2 * q(.502) > 2
    # Two endpoints with a first-layer disk between them.
    assert q(.99)**2 + q(.142)**2 > 1
    assert q(.01)**2 + q(.14)**2 < q(.15)**2
    assert q(.15) + q(.142) < 1
    # Two distinct occupied common neighbors of a first-layer pair.
    assert 1 - q(.14)**2 > q(.98)**2
    assert q(.520)**2 + F(1, 4) < 1
    # Second-layer heights and horizontal offsets.
    assert 1 + 9 * eps <= q(1.01)
    assert q(.865) - 9 * eps >= q(.855)
    assert 1 - q(.865) + 9 * eps < q(.15)
    assert q(.99) / 2 - q(.15) >= q(.34)
    assert q(.86)**2 + F(1, 4) < 1
    assert 2 * (q(.34) + q(.99)) > 2
    assert 2 - q(.34) - q(.99) <= q(.67)
    assert 2 - 2 * q(.34) <= q(1.32)
    assert q(.67)**2 + (q(1.59) - q(.855))**2 < 1
    y_squared = ((1 - (q(1.32)**2 + q(.15)**2) / 4)
                 * q(.99)**2 / (q(.99)**2 + q(.15)**2))
    assert y_squared > (q(1.59) - q(.855))**2
    assert q(.42)**2 + q(.90)**2 < 1
    assert q(.44)**2 + q(.90)**2 > 1
    assert q(.10)**2 + q(.42)**2 < q(.44)**2
    assert 2 * q(.44) < 1
    # Second-layer pairs separated by one empty slot.
    assert q(1.67) / 4 > q(.41)
    assert (q(1.59) - q(1.03))**2 + (q(1.67) / 2)**2 > 1
    assert (q(.67) - q(.34)) / 2 + q(.42) / q(1.67) < q(.99) / 2
    assert q(.66)**2 + q(.745)**2 < 1
    print("All rational separation checks passed.")


def ranks():
    # Per-pair charge in (1).
    for e, f in product((0, 1), repeat=2):
        possible = min(1 if e else 4, 2 if f else 4)
        assert possible <= 4 - 2*f - e
    # Coefficients of (m,a,b,c,t,q), suppressing O(1) constants.
    path = (0, 0, 1, 0, -1, 0)
    span = (-1, 3, 4, 0, -1, -2)
    first = (-1, 0, -1, 1, 1, 1)
    second = (-1, 0, -1, 2, 1, -1)
    result = tuple(5*u + 3*v + 7*w + x
                   for u, v, w, x in zip(path, span, first, second))
    assert result == (-11, 9, 9, 9, 0, 0), result
    assert 1 / (1 + F(11, 9)) == F(9, 20)
    print("Rank inequality coefficients", result)
    print("Maximum asymptotic chain edge fraction", F(9, 20))


def separation():
    eps = F(1, 1000)
    assert 3 * (1 - eps**2 / 2) - 2 * eps > 2
    # A, P, Q mark the three types of slots in section 6. No two
    # consecutive slots can have type A (a pair of span four).
    for n in range(10):
        for slots in product("APQ", repeat=n):
            word = "".join(slots)
            if "AA" in word:
                continue
            blocks = word.split("Q")
            separated = sum("A" in x for x in blocks[1:-1])
            assert separated >= word.count("A") - word.count("P") - 2
    # Coefficients of (m,s,c,p). Nonnegative combinations suppress O(1).
    combined = (-3, 3, 2, -1)
    second = (-1, -1, 2, 2)
    result = tuple(3*u + v for u, v in zip(combined, second))
    assert result == (-10, 8, 8, -1)
    # p >= 0, so 8(s+c) >= 10m-O(1).
    assert 1 / (1 + F(10, 8)) == F(4, 9)
    print("Refined rank coefficients", result)
    print("Refined asymptotic chain edge fraction", F(4, 9))


if __name__ == "__main__":
    geometry()
    ranks()
    separation()

# Part III. Coefficients of m, lambda on the left, then s,c,q,h,p,e on the right.
A = [(1,-1,1,0,0,2,1,0), (1,1,0,1,1,0,0,-1), (1,1,0,2,-1,0,0,0),
     (1,1,0,2,-1,-1,1,0), (1,1,0,F(2,3),1,-2,0,F(10,3))]
weights = (94,110,21,14,33)
total = tuple(sum(k*v for k,v in zip(weights,column)) for column in zip(*A))
assert total == (272,84,94,202,108,108,108,0)
assert total[2] + total[4] == total[3]
ratio = F(total[0], total[3])
assert ratio == F(136,101) and 1/(1+ratio)==F(101,237)
print("Triangle test", total, ratio, 1/(1+ratio))
