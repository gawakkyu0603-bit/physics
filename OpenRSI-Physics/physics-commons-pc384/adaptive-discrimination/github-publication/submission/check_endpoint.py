"""Verify the two-use witness by exact rational matrix operations."""

from fractions import Fraction as F
from math import sqrt

import numpy as np


def rational(rows):
    return np.asarray(rows, dtype=object)


identity = np.eye(3, dtype=int).astype(object)
u = rational([[36, 7, -5], [-10, 35, 13], [14, -11, 35]]) * F(1, 38)
u_inv = rational([[36, -5, 7], [14, 35, -11], [-10, 13, 35]]) * F(1, 38)
t = rational([[F(1, 4), 0, F(1, 8)],
              [0, F(1, 16), 0],
              [F(1, 4), 0, F(1, 8)]])

assert np.array_equal(u @ u_inv, identity)
# Rotation is orthogonal in the original basis and preserves the identity-path probe.
metric = np.diag([2, 1, 1]).astype(object)
assert np.array_equal(u.T @ metric @ u, metric)
assert np.array_equal(u @ rational([1, 1, 1]), rational([1, 1, 1]))
rotated = u @ t @ u_inv
energy_r = F(1, 4) + rotated[2, 2]
assert energy_r == F(10699, 23104) < F(1, 2)
s = t - rotated
coefficients = (s[0, 0], s[1, 0]/2 + s[0, 1], s[1, 1]/2 + s[2, 2]/4)
assert coefficients == (F(917, 11552), -F(431, 11552), -F(1633, 92416))
a, b, c = coefficients
m_lower = F(9, 10)
assert 2*a*m_lower+b > 0
gain_lower = (a*m_lower**2 + b*m_lower + c)/8
assert gain_lower > F(1, 625)
root = (27+sqrt(1033))/64
m = (root+1/32)/(root+1/8)
gain = (float(a)*m*m + float(b)*m + float(c))/(4*(1+m*m))
parallel_error = (1-root)/2
print(f"Exact endpoint energy, identity=1/2, replacer={energy_r}")
print("Rational coefficients", *(str(value) for value in coefficients))
print(f"Certified endpoint gain >= {gain_lower} > 1/625")
print(f"Parallel error={parallel_error:.12f}, adaptive error={parallel_error-gain:.12f}, gain={gain:.12f}")

# Conservative rational bounds on the roots in the angular continuity calculation.
assert F(19, 10)**2 > F(7, 2)
assert F(4, 3)**2 > F(7, 4)
h = F(1, 10_000)
p = 1-F(1, 2500)
assert p*(F(1, 2) + h*F(4, 3)) < F(1, 2)
margin = F(1, 625)-F(1, 5000)-h*(F(19, 10) + F(4, 3) + 2)
assert margin > F(8, 10_000)
print(f"Certified interior error gap > {margin} > 8/10000")
