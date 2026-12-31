"""Exact verification of the polynomial comparison in few.md, Python 3.9+."""
from fractions import Fraction as F
from math import comb


def inequality(y):
    t = 15+y
    u = t-3
    b = F(37, 20)
    p = (u**2-(t-2)*b**2)*u**4 + (t-2)*(t-3)*b**4*(u**2/2-(t-4)*b**2/6)
    q = u**4 - (t-1)*b**2*(u**2/2-(t-2)*b**2/6)
    return 4*(u+b)**2*p - u**3*(b*(t+1)+2*u)*q


def multiply(a, b):
    z = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i+j] += x*y
    return z


def main():
    log_lower = sum(F(2, j*3**j) for j in (1, 3, 5))
    assert 6*(1-log_lower) < F(37, 20)
    # Direct polynomial construction in the monomial basis.
    y = [F(0), F(1)]
    class Poly:
        def __init__(self, arg):
            if isinstance(arg, Poly):
                self.a = arg.a
            elif isinstance(arg, list):
                self.a = arg
            else:
                self.a = [F(arg)]

        def __add__(self, other):
            a, b = self.a, Poly(other).a
            c = [F(0)]*max(len(a), len(b))
            for row in (a, b):
                for i, x in enumerate(row):
                    c[i] += x
            return Poly(c)

        __radd__ = __add__

        def __sub__(self, other):
            return self + Poly(other)*(-1)

        def __rsub__(self, other):
            return other + self*(-1)

        def __mul__(self, other):
            return Poly(multiply(self.a, Poly(other).a))

        __rmul__ = __mul__

        def __truediv__(self, other):
            return self * F(1, other)

        def __pow__(self, n):
            out = Poly(1)
            for _ in range(n):
                out *= self
            return out

    coeff = inequality(Poly(y)).a
    assert len(coeff) == 9 and min(coeff) > 0
    for i, q in enumerate(coeff):
        print("coefficient", i, str(q))
    # Check denominators and expansion against the direct Taylor polynomials.
    for t in range(15, 24):
        u = t-3
        a = F(37, 20*u)
        lower = sum(comb(t-2, j)*(-a*a)**j for j in range(4))
        upper = -sum(comb(t, j)*(-a*a)**j for j in range(1, 4))/(t*a*a)
        assert 0 < lower <= (1-a*a)**(t-2)
        assert 0 < (1-(1-a*a)**t)/(t*a*a) <= upper
        margin = 4*(1+a)**2*lower-((t+1)*a+2)*upper
        assert sum(c*(t-15)**j for j,c in enumerate(coeff)) == margin*u**8
    print("PASS: all nine coefficients and the logarithm bound, exact rational arithmetic")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
