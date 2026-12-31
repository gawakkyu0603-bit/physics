"""Exact finite checks for the PC-91608 extension. Python standard library only.

These tests do not construct the common spectrum or verify the compactness
and dimension arguments. Those steps are analytic and topological.
"""

from fractions import Fraction as Q
from itertools import combinations, product

R = Q(3, 2)
L, C, D, E, U = -Q(7, 2), -Q(7, 4), -Q(8, 5), -Q(31, 20), Q(3, 2)


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def scaled_delay(r):
    # log(R/r) = -log(1-x). Bound by a positive geometric remainder.
    x = 1 - r / R
    require(0 <= x < 1, "log range")
    lower = 2*(r*r-1)**2 - Q(25, 8) - (1-r*r/R**2)/2
    lower += sum(x**i / i for i in range(1, 321))
    return lower, lower + x**321 / (321*(1-x))


def geometry():
    require(L < C < D < E < U, "time ordering")
    a, b, c = Q(1, 16), Q(4, 5), Q(6, 5)
    deriv = lambda r: 8*r**3-Q(68, 9)*r-1/r
    require(scaled_delay(a)[0]+a > U and scaled_delay(b)[1]+b < C,
            "inner range")
    require(-24 < deriv(a) < deriv(b) < -1, "inner derivative")
    require(scaled_delay(c)[1]-c < L and scaled_delay(R)[0]-R > E,
            "outer range")
    require(1 < deriv(c) < deriv(R) == 15, "outer derivative")
    require(C-2*b > L and E+2*R < U, "opposite endpoint ranges")
    lo, hi = Q(1493, 1000), Q(1496, 1000)
    require(D < scaled_delay(lo)[0]-lo < scaled_delay(hi)[1]-hi < E,
            "free interval")
    # 1 - 2*(23/25)^(65/2) > 6/7
    require(4*Q(23, 25)**65 < Q(1, 49), "boundary coefficient")
    print("Free radial interval contains [1.493, 1.496]")
    print("Lower-bound coefficient exceeds 6/7")


def cells():
    counts = []
    for d in range(6):
        buckets = {}
        for pos in product(range(3), repeat=d):
            key = tuple(x % 2 for x in pos)
            buckets.setdefault(key, []).append(pos)
        require(len(buckets) == 2**d, "color count")
        n = 0
        for cells_in_color in buckets.values():
            for x, y in combinations(cells_in_color, 2):
                require(any(abs(i-j) >= 2 for i, j in zip(x, y)),
                        "same-color closed cells meet")
                n += 1
        counts.append(n)
    print("Disjoint same-color cell pairs in dimensions 0 through 5:", counts)


def mul(a, b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(len(a))]


def compose(a, b):
    p = [Q(0)]*len(a)
    for v in a[::-1]:
        p = mul(p, b)
        p[0] += v
    return p


def inverse(a):
    # All expansions use displacements, so constant terms vanish.
    require(a[0] == 0 and a[1] > 0, "series inversion")
    p = [Q(0)]*len(a)
    p[1] = 1/a[1]
    for i in range(2, len(a)):
        p[i] = -compose(a[:i+1], p[:i+1])[i]/a[1]
    require(compose(a, p) == [0, 1]+[0]*(len(a)-2), "inverse identity")
    return p


def radial_jets():
    # Scaled lower endpoint T0(r)-r expanded about r0, with value subtracted.
    # Test every monomial q of degree 0 through 8 and invert the branch twice.
    r0 = Q(747, 500)
    N = 10
    ell = [Q(0)] + [Q((-1)**i, i)/r0**i for i in range(1, N+1)]
    ell[1] += 8*r0**3 - Q(68, 9)*r0 - 1
    ell[2] += 12*r0**2 - Q(34, 9)
    ell[3] += 8*r0
    ell[4] += 2
    p0 = inverse(ell)
    for j in range(N-1):
        q = [Q(i == j, 10000) for i in range(N-1)]
        # Multiply U'' + U'/r = -64 q by r = r0 + x.
        u = [Q(0), Q(0)]
        for i in range(N-1):
            rhs = -64*(r0*q[i] + (q[i-1] if i else 0))
            u.append((rhs-(i+1)**2*u[i+1])/(r0*(i+2)*(i+1)))
        new_p = inverse([x+y for x, y in zip(ell, u)])
        require(new_p != p0, "nontrivial displacement")
        change = [x-y for x, y in zip(inverse(new_p), ell)]
        # Recover q by series multiplication by the reciprocal radius.
        uprime = [(i+1)*change[i+1] for i in range(N)]
        ratio = mul(uprime, [(-1)**i / r0**(i+1) for i in range(N)])
        recovered = [-((i+2)*(i+1)*change[i+2]+ratio[i])/64
                     for i in range(N-1)]
        require(recovered == q, "local convergence normalization")
    print("Local inversion through order 10 recovers all 9 monomial jets")


if __name__ == "__main__":
    geometry()
    cells()
    radial_jets()
    print("Finite checks passed")
