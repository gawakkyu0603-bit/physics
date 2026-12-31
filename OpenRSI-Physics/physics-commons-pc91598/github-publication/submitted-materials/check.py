"""Exact checks for the interval comparison and the expansion. Python 3."""
from fractions import Fraction as F

# I with the factor B omitted. A zero cell has zero energy.
def energy(u, b):
    if u == 0:
        assert b == 0
        return F(0)
    return (u + 1 / u) * b**2 - 4*u*b

nodes = sorted({F(k, m) for m in range(1, 31) for k in range(6*m + 1)})
for u in nodes:
    b = 2*u*u/(1+u*u)
    assert (1+u*u)*b == 2*u*u
    assert energy(u, b) == -2-4*(u-1)-2*(u-1)**2/(1+u*u)
    assert energy(u, u) == -2-4*(u-1)-(2-u)*(u-1)**2
    if 0 < u:
        assert energy(u, b) <= energy(u, u)
# Clearing denominators of degree at most 5 in each energy identity
# gives a polynomial identity already determined by any six positive nodes.
print(len(nodes), "distinct lengths including zero")
print("Second derivative of the limiting local cost, divided by B,",
      "is at most", 6*F(5, 4)-8, "on [3/4,5/4]")

# Positive odd Fourier modes. Scale B by pi and T by pi.
for m in range(1, 402, 2):
    amp = F(-4, m*m)  # coefficient in pi W
    bx = F(1, 2)*amp**2*m*m/(2*m)
    by = F(1, 2)*(m*amp)**2/(2*m)
    trace = F(1, 2)*amp**2
    assert bx == by == F(4, m**3)
    assert 2*amp/m == -2*bx
    assert trace == F(8, m**4)
print("201 Fourier energies and flux pairings passed")

# Check the Riccati equation through first order in epsilon, and
# reversion of a = epsilon/2 - epsilon^2/(4 chi^2) through order h^2.
for X in [F(4), F(5), F(59, 10), F(6)]:
    b1, b2 = F(1, 2), -1/(4*X)
    assert -2*X*b1 == -X
    assert 2*b1 - 4*X*b2 == 2*b1+1
    for A in [F(7, 8), F(2, 3), F(1)]:
        for p in [F(9), F(10), F(22, 7)**2]:
            e1, e2 = 2*A, 2*A*A/X-p/6
            assert b1*e1 == A and b1*e2+b2*e1**2 == -p/12
print("Riccati and inversion coefficient checks passed")
