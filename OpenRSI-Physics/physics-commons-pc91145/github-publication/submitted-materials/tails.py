"""Rational enclosure for the coefficient in the exact small-s CDF.

Standard Python 3.10 or later. Run with assertions enabled.
"""
from fractions import Fraction as F
from math import isqrt


def pow32(num, den):
    """Closed enclosure of (num/den)^(3/2) with absolute error 1/2^56."""
    assert 0 <= num <= den
    m = isqrt((num**3 << 112)//(den**3))
    return F(m, 1 << 56), F(m+1, 1 << 56)


def bounds(k, i, n):
    lo, hi = pow32(i, n)
    p, P = pow32((k-1)*i+n, k*n)
    q, Q = pow32(i+(k-1)*n, k*n)
    # Return bounds for 2A, k*h1, k*h2 at v=i/n.
    return ((2*lo, max(F(0),(k-1)*lo+1-k*P), max(F(0),lo+k-1-k*Q)),
            (2*hi, (k-1)*hi+1-k*p, hi+k-1-k*q))


def area(k, width, a, b):
    # 0 <= u <= width, 0 <= v <= min(a-(k-1)u, (b-u)/(k-1)).
    # Here b/(k-1) <= 2 even for the rounded outer rectangles.
    assert b <= 2*(k-1)
    r = min(width, F(a,k-1), b)
    if k == 2:
        return r*(min(a,b)-r/2)
    c = min(r, max(F(0), F((k-1)*a-b, k*(k-2))))
    return c*(b-c/2)/(k-1)+(r-c)*(a-(k-1)*(r+c)/2)


def atan_interval(x):
    # Consecutive alternating partial sums at the positive argument 1/x.
    a = sum(F((-1)**j, (2*j+1)*x**(2*j+1)) for j in range(24))
    return a, a+F(1, 49*x**49)


def enclosure(n=1024, K=32):
    a, b = atan_interval(5)
    c, d = atan_interval(239)
    pi0, pi1 = 16*a-4*d, 16*b-4*c
    low = high = F(0)
    for k in range(2, K+1):
        L, H = bounds(k, 0, n)
        inner = outer = F(0)
        for j in range(1, n+1):
            l, h = bounds(k, j, n)
            # Width increases while both cut heights decrease.
            inner += area(k, L[0], l[1], l[2])
            outer += area(k, h[0], H[1], H[2])
            L, H = l, h
        assert isinstance(inner, F) and isinstance(outer, F)
        assert 0 < inner <= outer
        low += inner/(n*k*k)
        high += outer/(n*k*k)
    high += F(1, 6*(K-1)**3)
    lo = F(2,3)*(F(16,25)+F(4,5)*low)/pi1**4
    hi = F(2,3)*(F(16,25)+F(4,5)*high)/pi0**4
    print("1000000000 times lower and upper endpoints rounded outwards",
          int(lo*10**9), 1+int(hi*10**9))
    assert isinstance(lo,F) and isinstance(hi,F)
    assert F(4387794,10**9) < lo < hi < F(4387910,10**9)
    return lo, hi


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    enclosure()
