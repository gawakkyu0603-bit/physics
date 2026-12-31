"""Integer/rational checks for PC-91574. Python 3.9+, standard library.

Run python -I -B check.py. These checks concern the explicit initial
bracket. The arbitrary-precision existence argument is in certification.md.
"""
from collections import Counter
from fractions import Fraction as F
from math import isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


class Polynomial(Counter):
    """Sparse bivariate polynomial with integer coefficients."""

    def __add__(self, other):
        result = Polynomial(self)
        if isinstance(other, int):
            result[0, 0] += other
        else:
            result.update(other)
        return result

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        result = Polynomial()
        if isinstance(other, int):
            other = Polynomial({(0, 0): other})
        for (i, j), a in self.items():
            for (k, l), b in other.items():
                result[i+k, j+l] += a*b
        return result

    __rmul__ = __mul__


def upper():
    p = Polynomial({(1, 0): 1})
    q = Polynomial({(0, 1): 1})
    A, B = p*(p+2), q*(q+2)
    N = (p+1)*(p+q+2)*(A+B) + p*q*A*(p+q+3)
    D = (q+1)*(p+1)*(p+q+2)*(A+B)
    poly = (4+3*A)*D*D - (4+3*A+4*B)*N*N
    nz = {key: v for key, v in poly.items() if v != 0}
    check(min(nz.values()) > 0)
    check(sum(nz.values()) == 20583)
    print("nonzero coefficients, least, sum:", len(nz), min(nz.values()), sum(nz.values()))
    print("upper bound 9/8")


def atan_bounds(x):
    # Alternating series through 10 terms and the next term.
    a = sum((-1)**k * x**(2*k+1)/(2*k+1) for k in range(10))
    return a, a+x**21/21


def root_down(x):
    d = 10**10
    a = isqrt(x.numerator*d*d // x.denominator)
    check(F(a, d)**2 <= x < F(a+1, d)**2)
    return F(a, d)


def lower():
    # Machin's formula for pi and integral tail for sum j^{-3}.
    a, b = atan_bounds(F(1, 5))
    c, d = atan_bounds(F(1, 239))
    pl, ph = F(314159, 10**5), F(314160, 10**5)
    check(pl < 16*a - 4*d < 16*b - 4*c < ph)
    zeta = F(12021, 10000)
    check(sum(F(1, j**3) for j in range(1, 101)) + F(1, 2*100**2) < zeta)
    A, t = F(6, 7), F(7, 40)
    B = 2*A*zeta/pl**3
    nu_loss = root_down(A*(1-B)) + A/3 - B/2
    mu_loss = A + t/2 - sum(
        8*A/(ph*i)**2 * root_down(t/(t+(ph*i)**2/4))
        for i in range(1, 16, 2))
    check(nu_loss > F(114700, 10**5))
    check(mu_loss < F(75648, 10**5))
    check(nu_loss - mu_loss > F(781, 2000))
    print("nu loss > 1.14700, mu loss < 0.75648")
    print("lower bound > 781/2000")


if __name__ == "__main__":
    upper()
    lower()
    print("PASS")
