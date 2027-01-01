"""Exact finite comparisons for the recurrence and small-radius supplement."""

from fractions import Fraction as Q
from math import comb, factorial


def need(ok):
    if not ok:
        raise ArithmeticError("failed exact comparison")


def laguerre(n):
    return [Q((-1)**i * comb(n, i), factorial(i)) for i in range(n+1)]


def laguerre_difference(n):
    old = laguerre(n-1) + [Q(0)]
    return [a-b for a, b in zip(laguerre(n), old)]


def integral(a, b, t=Q(0), shift=0):
    # Polynomial product against u^shift exp(-(1+t)u) du.
    return sum(x*y*factorial(i+j+shift)/(1+t)**(i+j+shift+1)
               for i, x in enumerate(a) for j, y in enumerate(b) if x*y)


def coefficient(n, m, t):
    # Coefficient of z^m in sum_k binom(n,k) (z-1)^k / D_t(z)^(k+1).
    return sum(comb(n, k)*comb(k, j)*(-1)**(k-j)*comb(k+m-j, k)
               * t**(m-j) / (1+t)**(k+m-j+1)
               for k in range(n+1) for j in range(min(k, m)+1))


def test_polynomials():
    for t in (Q(0), Q(64, 63), Q(2), Q(3), Q(64)):
        for n in range(9):
            for m in range(9):
                need(coefficient(n, m, t) == integral(laguerre(n), laguerre(m), t))
    for n in range(1, 9):
        for m in range(1, 9):
            gram = integral(laguerre_difference(n), laguerre_difference(m), shift=-1)
            need(gram == Q(int(n == m), n))
    print("Laguerre kernel comparisons 405, difference Gram entries 64")


def test_endpoint():
    r = Q(1, 64)
    s = 1-r
    log_lower = 2 * sum(Q(1, (2*j+1)*3**(2*j+1)) for j in range(3))
    log_upper = log_lower + 2*Q(1, 7*3**7)/(1-Q(1, 9))
    need(Q(".5") < log_lower < log_upper < Q(".694"))
    need(Q(".177")**2 > 2*r and Q(".992")**2 < s)
    l = Q(".177") / s * (8*Q(".694")/(2*Q(".992")) - 1)
    need(l < Q(".324"))
    x = Q(1, 9) + 2/(9*s*s) + 8/(81*s**4)
    y = r/2 + 2*Q(".324")**2 * (1+r*6*Q(".694")/s**2)
    need(x < Q(".446") and (1-r*r)/9 > Q(".111"))
    need(y < Q(".235") and r/2 < Q(".008"))
    margin = ((Q(2, 3)-Q(".446"))*(Q(2, 3)-Q(".235"))
              - (Q(".446")-Q(".111"))*(Q(".235")+Q(".008")))
    need(margin > 0)
    print("Upper bounds for source sum, S11 and S22:", l, x, y)
    print("Lower bound for the determinant gap:", margin)


if __name__ == "__main__":
    test_polynomials()
    test_endpoint()
