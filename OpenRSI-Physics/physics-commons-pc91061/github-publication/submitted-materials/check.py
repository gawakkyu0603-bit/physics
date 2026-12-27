# SPDX-License-Identifier: Apache-2.0
"""Exact consistency checks for the dual kernels. Python 3 standard library."""
from fractions import Fraction as F
from math import factorial


def exp_tail(coefs):
    # Integral from v to infinity of exp(-y)*poly(y) dy, without exp(-v).
    a = [0] * len(coefs)
    for j in reversed(range(len(a))):
        a[j] = coefs[j] + ((1+j)*a[j+1] if j+1 < len(a) else 0)
    return a


def cubic_normalization(poly):
    # Integral against u^2 du after the u^-3 rescaling and the exponential.
    assert poly[0] == 0
    return sum(c * factorial(j-1) for j, c in enumerate(poly) if j)


f = [0, -2, 1]
df = [0] + [(j+1)*f[j+1] - f[j] if j+1 < len(f) else -f[j]
            for j in range(len(f))]
assert exp_tail(f) == [0, 0, 1]
assert exp_tail(df) == [0, 0, 1, -1]
assert cubic_normalization(exp_tail(f)) == 1
assert cubic_normalization(exp_tail(df)) == -1
print("PASS both tail polynomials and normalization constants +1, -1")

count = 0
for a in range(1, 26):
    for b in range(1, 26):
        s = F(a, b)
        # Check the Laplace cancellation for density u^2 by integration.
        assert s*s*F(2, s**3) - 2*s*F(1, s**2) == 0
        # Synthetic two-point tilted laws of variance 1/s^2.
        x0 = F(a + 1, 13)
        x1 = 1/(s*s*x0)
        m = 1 + x0
        law = [(m-x0, x1/(x0+x1)), (m+x1, x0/(x0+x1))]
        q = lambda x: (x-m)**2 - 1/s**2
        assert sum(p*q(x) for x, p in law) == 0
        k3 = sum(p*(x-m)**3 for x, p in law)
        derivative = sum(p*x*(2*(x-m)-s*q(x)) for x, p in law)
        assert derivative == s*(2/s**3 - k3)
        count += 1
print("PASS", count, "rational Laplace and contact identity tests")
