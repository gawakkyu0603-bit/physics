# SPDX-License-Identifier: Apache-2.0
"""Exact arithmetic checks of example.md, using only the standard library."""
from fractions import Fraction as F
from itertools import product


def check(condition):
    if not condition:
        raise ArithmeticError("determinant check failed")


def sq(x):
    # Small Gaussian integers throughout. All components are exactly represented.
    return int(x.real)**2 + int(x.imag)**2


def determinant(u, v, y, z):
    # The four input coefficients in the note are multiplied here by
    # sqrt(5), sqrt(5), sqrt(5/3), 10 to leave just one radical in det.
    a = sq(u) + sq(v)
    d1 = 4*a + sq(y) + 50*sq(z)
    d2 = a + F(2, 3)*sq(y) + 50*sq(z)
    h = y*u.conjugate() + 7*z*v.conjugate()
    k = z*y.conjugate()
    # Upper off-diagonal h + sqrt(6) k/3.
    U, T = 5*a, F(5, 3)*sq(y) + 100*sq(z)
    check(d1 + d2 == U + T)
    det0 = d1*d2 - sq(h) - F(2, 3)*sq(k)
    det1 = -F(2, 3)*int((h*k.conjugate()).real)
    lower = F(4, 25)*(U + T)**2 + F(1, 25)*(100*U*sq(z) + T*T)
    # Certify even after choosing the worse sign of sqrt(6).
    check(det0 >= lower and (det0-lower)**2 >= 6*det1**2)
    if v == z == 0:
        check(det1 == 0)
        check(det0 == F(4, 25)*(U + T)**2 + F(2, 25)*T*T)
    if y == z == 0:
        check(det0 == F(4, 25)*U**2 and det1 == 0)


# Exact coefficient margin in the uniform proof.
check(F(1, 25) > F(1, 250))
check((F(1, 25) - F(1, 250))**2 >= F(2, 50**2))
grid = [complex(a, b) for a, b in product((-1, 0, 1), repeat=2)]
for args in product(grid, repeat=4):
    determinant(*args)
print("determinant inequalities with complex coefficients", len(grid)**4)
print("quartic identities in span(X,Y)", len(grid)**2)
print("flat identities in span(X,B)", len(grid)**2)
