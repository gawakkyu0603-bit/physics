"""Exact checks for the constants and algebra of proof.md. Standard library."""

from fractions import Fraction as Q
from math import gcd, isqrt


def require(condition):
    if not condition:
        raise ArithmeticError("a check failed")


def root_upper(x):
    x = Q(x)
    scale = 10**12
    n = isqrt(x.numerator * scale**2 // x.denominator)
    require(Q(n, scale)**2 <= x < Q(n+1, scale)**2)
    return Q(n+1, scale)


def midpoint_sum(first, step, twice_power):
    # x^(-p) is convex, and the interval width at each lattice point is step.
    direct = sum(root_upper(Q(1, j**twice_power)) for j in range(first, 8, step))
    start = 7 + Q(step, 2)
    tail = 2 * root_upper(start**(2-twice_power)) / (step*(twice_power-2))
    return direct + tail


def constants():
    a, b, c, f = (midpoint_sum(*args) for args in
                  ((3, 1, 3), (3, 2, 3), (3, 1, 7), (2, 1, 5)))
    require(a < Q("1.26") and b < Q(".69") and c < Q(".04") and f < Q(".343"))
    require(root_upper(Q(1, 27)) < Q(".2"))
    x, d, eps = Q(".36"), Q("1.001"), Q("1e-4")
    require(x - x**3/6 > Q(".352") > d*f + eps)
    require(1 - x**2/6 > Q(".97"))
    require(4/(1 - 2*x*x) < 6)
    # Only displayed rational bounds are used from here on.
    top0 = Q("1.26") * Q(".69")
    top2 = Q("1.26") * (Q(".4")*6 + 36*Q(".04"))
    require(top0 == Q(".8694") and top2 == Q("4.8384"))
    low0 = (1-x*x/2)**2
    low2 = low0*2*(4*Q(".97") - Q(".5"))
    require(low0 > Q(".874") and low2 > Q("5.90"))
    gap = Q(".874") - d*d*top0
    require(Q("5.90") > d*d*top2)
    require(gap > Q(".0028") > 3*(1+6*x)*eps)
    require(d*root_upper(top0+top2*x*x) + root_upper(Q(".874") + Q("5.90")*x*x) < 3)
    print("midpoint upper bounds", a, b, c, f)
    print("squared-amplitude gap at least", gap)


def algebra():
    # First-order shift identity: U = w - d*(w'-o')/2, R = w^2 - d*w*w'.
    triples = 0
    for w0 in range(1, 11):
        w = Q(w0, 5)
        for dw in range(-5, 6):
            for do in range(-5, 6):
                du, dr = -Q(dw-do, 2), -w*dw
                require((2*w*du*w*w - w*w*dr) / w**4 == do/w)
                triples += 1
    # Check the geometric-sum inequality by polynomial evaluation in cos(x).
    # The difference after clearing denominators is
    # (1-c) * ((2c+1)^2 + r*(4c^2+6c+1) + 2r^2*(1+c)).
    checks = 0
    for i in range(101):
        c = Q(i, 100)
        for j in range(101):
            r = Q(j, 100)
            diff = (1 + 2*r*c + r*r) - (1+r)*(4*c**3-3*c+r*(2*c*c-1))
            check = (1-c)*((2*c+1)**2+r*(4*c*c+6*c+1)+2*r*r*(1+c))
            require(diff == check and diff >= 0)
            checks += 1
    for q in range(3, 10001):
        p = (q-1)//2 if q%2 else q//2 - (1 if q%4 == 0 else 2)
        require(gcd(p, q) == 1 and q-2*p in (1, 2, 4) and 6*p >= q)
    print("shift coefficients", triples, "geometric comparisons", checks, "windings", 9998)


if __name__ == "__main__":
    constants()
    algebra()
