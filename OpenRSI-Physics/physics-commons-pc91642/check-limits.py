# SPDX-License-Identifier: Apache-2.0
"""Exact local checks of the rational-level obstruction. Python >= 3.10."""
from fractions import Fraction as Q
from math import gcd


def need(test):
    if not test:
        raise ArithmeticError("comparison failed")


def prod(x, y):
    a, b = x
    c, d = y
    return (a*c - b*d, a*d + b*c)


def norm(x):
    return sum(t*t for t in x)


def point(t):
    return ((1-t*t)/(1+t*t), 2*t/(1+t*t))


def unit_check(q, lam, u):
    # A common leading coefficient would force the two norms to agree.
    b = lam*(q-1)
    z = (q-b*u[0], -b*u[1])
    need(norm(u) == 1)
    excess = norm(z) - (q-b)**2
    need(excess == 2*q*b*(1-u[0]))
    need((excess == 0) == (u == (1, 0)))
    need(excess >= 0)
    # Multiplication by u^(q-1) cannot change that conclusion.
    p = (1, 0)
    for _ in range(q-1):
        p = prod(p, u)
    need(norm(prod(p, z)) == norm(z))


count = 0
for q in range(2, 17):
    for k in range(1, 10):
        lam = Q(k, 10)
        for a in range(-12, 13):
            unit_check(q, lam, point(Q(a, 7)))
            count += 1
        unit_check(q, lam, (-1, 0))
        count += 1
        # Laurent graph z=w^(-q)+r/w. Compare the two residues in (E).
        for M in (Q(1), Q(2, 7), Q(21, 5)):
            r = q*M/((1-lam)*(1-q))
            need(r < 0)
            # In lambda*z+((lambda-1)*w+C)*z' the w^-1 coefficient
            # is lambda*r + (1-lambda)*r - q*M.
            need((lam+(1-lam)*q)*r == r-q*M)
print("unit-circle comparisons", count, "residue checks", 15*9*3)

# Local equation x^k=w^l. g branches of degrees l/g and k/g.
seen = 0
for k in range(1, 65):
    for l in range(1, 65):
        g = gcd(k, l)
        h, e = l//g, k//g
        need(k*h == l*e and gcd(h, e) == 1)
        need((e == 1) == (l % k == 0))
        # A power w^(-l/k) times a holomorphic unit has
        # a slot for w^-1 only when l/k is a positive integer.
        need(((h-e) >= 0 and (h-e) % e == 0) == (e == 1))
        seen += 1
print("local degree pairs", seen)
