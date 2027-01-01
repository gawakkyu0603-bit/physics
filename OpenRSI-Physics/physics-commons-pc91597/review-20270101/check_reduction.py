"""Finite exact tests for supplement.md, sections 3 and 5.
Python 3.9+ standard library. No numerical approximation to an operator limit.
"""
from fractions import Fraction as F
from math import comb


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def add(p, q, scale=1, shift=0):
    for j, x in q.items():
        p[j + shift] = p.get(j + shift, F(0)) + x * scale


def clean(p):
    return {j: x for j, x in p.items() if x}


def inner(p, q):
    return sum(2 * a * b / (i + j + 1)
               for i, a in p.items() for j, b in q.items() if (i+j) % 2 == 0)


def generate(a, b, count):
    # (j+1) f_{j+1} = a(j) X f_j + b(j) f_{j-1}
    polys = [{0: F(1)}]
    for j in range(count):
        u = {}
        add(u, polys[j], F(a(j), j+1), 1)
        if j:
            add(u, polys[j-1], F(b(j), j+1))
        polys.append(clean(u))
    return polys


def derivative2(p):
    return {j-2: v*j*(j-1) for j, v in p.items() if j >= 2}


def target(m, power):
    return {m+2*i: F((-1)**i * comb(power, i)) for i in range(power+1)}


def raw_inverse(m, power):
    mu = {}
    for n, val in target(m, power).items():
        if n >= 4:
            add(mu, derivative2(P[n-2]), val * F(2*n-3, 6))
    return clean(mu)


def row(j, m, power):
    # Independent coefficient expression in ordinary Legendre polynomials.
    return F(2*j+1, 12) * sum(
        (2*n-3)*((n-2)*(n-1)-j*(j+1))*v
        for n, v in target(m, power).items()
        if n >= j+4 and (n-j) % 2 == 0)


def mult_x(p):
    result = {}
    for j, val in p.items():
        result[j+1] = result.get(j+1, 0) + val * F(j+1, 2*j+1)
        if j:
            result[j-1] = result.get(j-1, 0) + val * F(j, 2*j+1)
    return clean(result)


def defect(m):
    # R4((1-w^2)^2 w^m) + 4(1-X^2) R4(w^(m+2)) in ordinary P_j.
    p = {j: row(j, m, 6) for j in range(m-2, m+9, 2)}
    q = {j: row(j, m+2, 4) for j in range(m-2, m+7, 2)}
    add(p, q, 4)
    add(p, mult_x(mult_x(q)), -4)
    d = sum(F(2, 2*j+1) * v*v for j, v in clean(p).items())
    return d / (m+1)**5


P = generate(lambda j: 2*j+1, lambda j: -j, 48)
K = generate(lambda j: 2*j-3, lambda j: 4-j, 48)

for n in range(4, 49):
    rhs = {}
    a = F(3, n*(n-1)*(n-2)*(n-3))
    for r, c in enumerate((1, -2, 1)):
        add(rhs, derivative2(P[n-2]), a*c, 2*r)
    require(clean(rhs) == K[n], ("kernel coefficient", n))
print("45 exact kernel identities at orders 4 through 48 passed.")

for m in range(1, 33):
    aux = raw_inverse(m, 4)
    rebuilt = {}
    for j in range(m+5):
        v = row(j, m, 4)
        if v:
            require(m-j in (-4, -2, 0, 2), ("offset", m, j))
            add(rebuilt, P[j], v)
    require(clean(rebuilt) == aux, ("R4", m))
    mu = raw_inverse(m, 6)
    for x in (-1, 1):
        require(sum(x**j * a for j, a in mu.items()) == 0, ("endpoint", m, x))
    B = target(m, 6)
    for n in range(4):
        require(inner(mu, K[n]) == B.get(n, 0), ("low mode", m, n))
    # Test the sparse defect against direct integration of the full polynomial.
    if m >= 4:
        u = raw_inverse(m+2, 4)
        add(mu, u, 4)
        add(mu, u, -4, 2)
        require(inner(mu, mu) == (m+1)**5 * defect(m), ("defect", m))
print("32 R4 expansions, 64 endpoints, 128 low modes and 29 defect norms passed.")

values = [defect(2**j) for j in range(5, 15)]
require(all(a > b > 0 for a, b in zip(values, values[1:])), "sample decay")
print("Squared normalized defect decreases on m = 2^5,...,2^14.")
print("These are finite checks. Compactness follows from the proof of (F).")
