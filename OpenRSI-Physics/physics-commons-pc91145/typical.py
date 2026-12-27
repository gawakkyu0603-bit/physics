"""Independent arithmetic and distribution diagnostics for typical.md.

Use python -I typical.py with Python 3.10 or newer.
Only the Python standard library is needed. Finite tests do not prove limits.
"""
from bisect import bisect_right
from fractions import Fraction as F
from math import ceil, cos, floor, fsum, gcd, hypot, log, pi, sin, sqrt
from random import Random

BETA = sqrt(2)/(3*pi)
ZETA2 = pi*pi/6


def farey():
    """Test the basis and both offset coordinates in exact arithmetic."""
    checks = 0
    for n in (5, 11, 24, 61):
        fs = sorted(F(a, q) for q in range(1, n+1)
                    for a in range(q+1) if gcd(a, q) == 1)
        Q = F(n)+F(1, 3)
        for left, right in zip(fs, fs[1:]):
            q, p = left.denominator, right.denominator
            assert q+p > n and right-left == F(1, q*p)
            for rho in (F(1, 7), F(5, 8)):
                r = 12+left+(right-left)*rho
                J = 3*r**2+1/r
                X, Y = q/Q, p/Q
                V, W = rho/Y, -(1-rho)/X
                a, b = (12+left)*q, (12+right)*p
                assert X*W-Y*V == -1
                assert (V, W) == (Q*(r*q-a), Q*(r*p-b))
                g, h = (1-rho)*J/q+F(3*p, 4), rho*J/p-F(3*q, 4)
                assert (g*X+h*Y, g*V+h*W) == (J/Q, Q*F(3, 4))
                checks += 1
    print("Exact Farey coordinate tests", checks)


def constants():
    """Integrate in the classical modular domain, independent of (T8).

    Its density is (3/pi) du dv/v^2, |u| <= 1/2 and u^2+v^2 >= 1.
    The shortest length is v^(-1/2). For a cutoff h below 1 the
    probability of length below h is 3*h^2/pi. After scaling, the
    radial integral of 2*z*(1-z*width)_+ gives 1/(3*width^2).
    """
    n = 100000
    area = fsum(2*BETA*((i+.5)/n)**1.5 for i in range(n))/n

    def inverse_width(angle):
        x, y = cos(angle), sin(angle)*BETA
        values = (0., x+y, x-y)
        return 1/(max(values)-min(values))**2

    large = fsum(inverse_width(2*pi*(i+.5)/n) for i in range(n))/(pi*n)
    print(f"Small and large tail coefficients {area:.10f} {large:.10f}")
    assert abs(area-4*BETA/5) < 1e-9
    assert abs(large-1/(4*BETA*ZETA2)) < 2e-8


def sample_reduced(rng):
    """Classical modular domain, with rotation and uniform translation."""
    while True:
        u = rng.random()-.5
        v = 1/(rng.random()*1.155)
        if u*u+v*v >= 1:
            break
    a = rng.random()*2*pi
    return 1/sqrt(v), u, cos(a), sin(a), rng.random(), rng.random()


def sample_shear(rng):
    """A synthetic test of varying center and shear in (T6).

    The exact physical center is not needed for testing equidistribution.
    Take B=C*r^3*log r and random r in [10000,20000].
    Reduce the columns by the Euclidean algorithm, without Farey intervals.
    """
    r = 10000*(1+rng.random())
    B = 8*r**3*log(r)/(3*pi**4)
    Q = B**.6/r
    a, b = 1/Q, Q*(r-floor(r))
    c, d = 0., Q
    while True:
        if c*c+d*d < a*a+b*b:
            a, b, c, d = c, d, a, b
        k = round((a*c+b*d)/(a*a+b*b))
        if k == 0:
            break
        c, d = c-k*a, d-k*b
    if a*d-b*c < 0:
        c, d = -c, -d
    assert abs(a*d-b*c-1) < 1e-6
    ell = hypot(a, b)
    u = (a*c+b*d)/(ell*ell)
    x, y = B/(r*Q), .75*Q
    return ell, u, a/ell, b/ell, (d*x-c*y) % 1, (a*y-b*x) % 1


def first_hit(params, end):
    ell, u, ca, sa, slope, height = params
    bound = end*sqrt(1+BETA**2*end)
    first = float("inf")
    for row in range(ceil(-bound*ell-height), floor(bound*ell-height)+1):
        Y = (row+height)/ell
        shift = slope+u*(row+height)
        for col in range(ceil(-bound/ell-shift), floor(bound/ell-shift)+1):
            X = ell*(col+shift)
            x = ca*X-sa*Y
            if 0 < x < first and (sa*X+ca*Y)**2 < BETA**2*x**3:
                first = x
    return first


def distribution():
    rng = Random(91145)
    n = 16000
    grid = (.4, 1., 1.5, 2., 3., 4., 6.)
    results = [sorted(first_hit(sampler(rng), grid[-1]) for _ in range(n))
               for sampler in (sample_reduced, sample_shear)]
    print("s, modular-domain CDF, synthetic moving-shear CDF")
    for s in grid:
        a, c = [bisect_right(t, s)/n for t in results]
        print(f"{s:3.1f} {a:.6f} {c:.6f}")
        area = 4*BETA/5*s**2.5
        assert abs(a-c) < .025
        assert min(a, c) > area-.5*area**2-.018
        assert max(a, c) < area+.018


if __name__ == "__main__":
    farey()
    constants()
    distribution()
