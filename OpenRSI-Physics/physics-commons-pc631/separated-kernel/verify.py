"""Cross-check the original cosine Gram kernel against the positive integral.
Python 3 with mpmath 1.3.0. All logarithms/exponentials use 50 decimal digits.
"""
from functools import cache

import mpmath as mp

mp.mp.dps = 50
one = mp.mpf(1)


@cache
def fourier(a, t):
    t %= 2
    if t == 0:
        return mp.zeta(a) / mp.pi**a
    if t == 1:
        return -mp.altzeta(a) / mp.pi**a
    return mp.re(mp.polylog(a, mp.expjpi(t))) / mp.pi**a


def gram(a, v, w):
    f = lambda t: fourier(a, t)
    return f(v-w) + f(v+w) - 2*f(v) - 2*f(w) + 2*f(0)


def check(a, x, z):
    mass = gram(a, one, one)
    g = gram(a, x, one-z) - gram(a, x, one)*gram(a, one-z, one)/mass
    residual = g - gram(a, x, one)*gram(a, z, one)/mass
    gap = one - (x+z)
    k = mp.sin(mp.pi*a/2) / mp.pi

    def weight(s):
        return (mp.expm1(-s*x)*mp.expm1(-s*z))**2 / (-mp.expm1(-2*s))

    def integrand(s):
        return k * mp.exp(-s*gap)*weight(s) / s**a

    if x*z == 0:
        integral = mp.mpf(0)
    elif gap == 0:
        # Integrate the leading power analytically on [1,infinity).
        tail = lambda s: k*(weight(s)-1) / s**a
        integral = mp.quad(integrand, [0, 1]) + mp.quad(tail, [1, 8, mp.inf]) + k/(a-1)
    else:
        integral = mp.quad(integrand, [0, 1, 8, mp.inf])
    error = abs(residual-integral)
    assert error < mp.mpf("1e-40"), (a, x, z, error)
    p = 5-a
    lower = k*mp.gamma(p)*(1-2**(-p))*mp.zeta(p)*x*x*z*z
    assert residual > lower if x*z else abs(residual) < mp.mpf("1e-45")
    print(f"a={float(a):.2f}  x={float(x):.3f}  z={float(z):.3f}  "
          f"R={mp.nstr(integral, 14)}  absolute difference < 1e-40")


if __name__ == "__main__":
    for a in (5*one/4, 3*one/2, 7*one/4):
        for x, z in ((one/8, one/4), (one/4, 3*one/4), (0*one, one/2)):
            check(a, x, z)
