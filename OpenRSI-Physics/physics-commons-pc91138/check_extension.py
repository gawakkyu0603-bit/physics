"""Numerical tests for the signed sector coefficient in extension.md, section D.

Run python -B check_extension.py with standard Python. No interval error bounds are claimed.

The independent formula is for 0 < p < 2. Schlaefli's representation for I_nu
has a cosine integral on [0,pi] and a Laplace integral proportional to
-sin(pi nu). Multiply its terms at nu = j p by r**j, then let r increase to 1.
The cosine sum is the Poisson kernel at p times the angular variable. Only
the half mass at 0 remains, giving exp(v) in P_p(v). In the Laplace integral
the sine sum tends to sin(pi p)/(2(cosh(p x)-cos(pi p))). For fixed 0<p<2
its denominator stays separated from zero, uniformly for r near 1 on bounded
x, and the sum has an exponential tail. Thus
    D_p(v) = -p sin(pi p)/pi * int_0^infty
             exp(-v(1+cosh x))/(cosh(p x)-cos(pi p)) dx.
Integrating v**(-1/2) D_p(v) as in section 8 gives the second test.
"""

from math import cosh, fsum, pi, sin, sinh, tanh


def midpoint(f, stop, n):
    h = stop/n
    return h*fsum(f((j+.5)*h) for j in range(n))


def coefficient(p):
    def integrand(x):
        if x <= .015:
            q = sum(a*(p**(2*j)-1)*x**(2*j-1)
                    for j, a in enumerate((1/3, -1/45, 2/945, -1/4725), 1))
        else:
            q = p/tanh(p*x)-1/tanh(x)
        return q/sinh(x)
    return midpoint(integrand, 40, 32768)/(2*pi)


def sector(p):
    if p == 1:
        return 0.
    sq = sin(pi*p/2)**2

    def integrand(x):
        return .5/(cosh(x/2)*(sinh(p*x/2)**2+sq))
    return -p*sin(pi*p)*midpoint(integrand, 40, 262144)/(4*pi)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    prev = -float('inf')
    for n in (501, 550, 600, 667, 750, 900, 999, 1000, 1001, 1100, 1250, 1500, 1850, 1999):
        p = n/1000
        val = coefficient(p)
        independent = sector(p)
        err = abs(val - independent)
        assert err < 1e-11
        assert val > prev and (val*(p-1) > 0 or val == p-1 == 0)
        prev = val
        print(f'{p:5} {val: .13f} {err:.3g}')
    assert abs(coefficient(2)-.25) < 1e-11
