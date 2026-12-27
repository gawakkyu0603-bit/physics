"""PC-91110. Exact checks of the numerical margins in proof.md.

Run with a stock Python 3 interpreter. No external data or dependencies.
This verifies elementary constants. The analytic deductions are in the paper.
"""
from fractions import Fraction as F
from math import factorial, isqrt

if not __debug__:
    raise RuntimeError("Run without -O so that assertions are enabled.")


def root(a, up=False):
    """Enclose a square root between adjacent multiples of 10^-12."""
    n = 10**12
    return F(isqrt(int(a * n**2)) + int(up), n)


def cos_lower(x):
    """Alternating series on [0,1.5]."""
    assert 0 <= x <= F("1.5")
    return sum((-1)**j * x**(2*j) / factorial(2*j) for j in range(8))


def sin_lower(x):
    assert 0 <= x <= F("1.5")
    return sum((-1)**j * x**(2*j+1) / factorial(2*j+1) for j in range(8))


def exp_upper(x):
    """Bound the tail from degree 12 by a geometric series."""
    assert 0 <= x <= 1
    return (sum(x**j / factorial(j) for j in range(12))
            + x**12 / factorial(12) / (1-x/13))


def ratio_square(r):
    return (1-r)**2 / (1+r**2)


def endpoints(bound, *rs):
    for r in rs:
        assert ratio_square(r) > bound**2


def atan_sum(x, n):
    return sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(n))


# Machin's identity and alternating arctangent bounds
pi_lo, pi_hi = F("3.14159"), F("3.14160")
assert pi_lo < 16*atan_sum(F(1, 5), 10) - 4*atan_sum(F(1, 239), 5)
assert pi_hi > 16*atan_sum(F(1, 5), 11) - 4*atan_sum(F(1, 239), 4)


# Throughout, coefficients such as (mu+a)/mu, 1/m and mu/m decrease.
a = F(5, 3)                      # lowest column for the large-column argument
m, M = a-F("0.5"), a+F("0.5")
tiny = F(1, 10**6)               # c*L**2 <= tiny
eps = F("0.205")

# Sections 1 and 2. Detector and generator perturbation, then small columns.
assert 2/(1-tiny/a**2) < F("2.01")
assert root(F(2), True)*(root(F(1, 48), True) + tiny*(a+1)/a**2) < eps
endpoints(eps, F("1.35"))
assert cos_lower(F("2.72")/2) > eps
assert (1+F("1.35")**2)*a**2 < F("2.81")**2
assert cos_lower(F("2.81")/2) > F("0.16")
assert (eps**2-F("0.16")**2)/(1-F("0.16")**2) < F("0.14")**2
endpoints(F("0.14"), F("1.23"))
assert (1+F("1.23")**2)*a**2 < F("2.65")**2
print("1-2  PASS   perturbations and small columns")

# Section 3. Real part of the scalar equation and energy bound.
assert M/a <= F("1.3")
xi = 260*tiny/a
assert xi**2 + 2*tiny/a**2*xi*M < F("0.01")
assert 3*M+F("2.25") > F("0.01")+2*(M+F("1.5"))/m
eta, z = a+2, a+F("2.01")
assert xi+eta < z and xi/m < F("0.01")
assert (eta**2-a**2)/4 <= F("1.6")*a
assert (M**2-a**2)/4 <= F("0.3")*a
assert (xi**2+2*xi*eta+2*tiny/a**2*z*M)/4 < F("0.01")*a
assert z/(2*m) <= a
assert 1+F("1.6")+F("0.3")+F("0.01")+1 < 4
assert 2/m < 2*root(a)
assert 1+(2*a+F("2.51"))**2/(4*a) < 5*a
assert eta/m == F(22, 7) and 1/m**2 == F(36, 49)
assert 5*(260*(eta/m+1/m**2)+eta/a) < 6000
assert 6000*tiny == F("0.006")
assert (1-F(1, 200))*m > 1
print("3    PASS   near-axis energy and strip")

# Section 4. Use exact bounds for every entry of the frequency table.
for row in [
    "0.862 0.32 0.66 2.48 0.15 0.36 0.57 1.75",
    "0.381 0.25 0.51 2.63 0.024 0.261 0.68 1.47",
]:
    u, delta, width, p, shift, ratio, lo, hi = map(F, row.split())
    first = (u == F("0.862"))
    mu0 = a if first else pi_lo
    assert 1/(F("0.995")*(mu0-F("0.5"))) < u
    assert eps*exp_upper(u/2) < delta
    assert sin_lower(width/2) > delta
    assert pi_lo-width > p
    p_min = p if first else root(pi_lo**2-u**2)
    omega_min = max(p, mu0)
    assert u**2/(2*p_min) < shift
    assert delta**2/(1-delta**2)*(1+u**2/omega_min**2) < ratio**2
    endpoints(ratio, lo, hi)
    span = (pi_hi if first else F(9))*(root(1+hi**2, True)-root(1+lo**2))
    bound = F("2.74") if first else F("5.14")
    assert span < bound < 2*pi_lo-2*(width+shift)
    print("4    PASS   row", row, "  span <=", float(span))
m9, M9 = F("8.5"), F("9.5")
d = F("2.01")/m9**2
assert d*M9 < 1
assert 2*d*M9**2/(1-(d*M9)**2) < F("5.42")
assert F("1.47")**2 < F("0.83")**2*(1+F("1.47")**2)
assert F("5.42")*F("0.83") < F("4.50") < 2*pi_lo-2*F("0.534")
print("4    PASS   large columns")

# Section 5. Interior of the segment between two common zeros.
u, p = F("0.862"), F("2.32")
assert F("2.48")**2-u**2 > p**2
assert u**2/(2*p) < F("0.17")
assert F("0.66")+F("0.17") == F("0.83")
x = F("0.83")/2
assert cos_lower(x) > F("0.91")
assert sin_lower(x)+x**17/factorial(17) < F("0.41")
ex = exp_upper(u/2)
assert (ex-1/ex)/2 < F("0.45")
assert F("0.57")**2 > F("0.49")**2*(1+F("0.57")**2)
assert u/p < F("0.38")
slope = (F("0.49")*F("0.91")-F("0.38")*F("0.41")*F("0.45"))/2
assert slope > F("0.18") > F("0.16") > eps*ex/2
print("5    PASS   signed derivative before perturbation >", float(slope))

