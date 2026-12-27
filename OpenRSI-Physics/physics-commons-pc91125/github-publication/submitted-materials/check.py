"""Numerical consistency checks and a rational enclosure of the slit constant.

Run with Python 3.10+, NumPy, SciPy. The assertions concern only the displayed
identities and selected numerical tests. The recovery proof is analytic.
"""
from fractions import Fraction as F
from math import comb, floor, pi

import numpy as np
from scipy.integrate import quad
from scipy.special import ellipj, ellipk, jv


def atan_interval(x, n=36):
    s = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(n))
    assert n % 2 == 0
    return s, s + x**(2*n+1) / (2*n+1)


def constant():
    # Machin identity and the complete elliptic integral series at k=1/2.
    p, q = atan_interval(F(1, 5))
    r, s = atan_interval(F(1, 239))
    p0, p1 = 16*p-4*s, 16*q-4*r
    n = 40
    lower = sum(F(comb(2*j, j)**2, 64**j) for j in range(n))
    upper = lower + F(4, 3)*F(comb(2*n, n)**2, 64**n)
    lo, hi = 4/(p1*upper), 4/(p0*lower)
    scale = 10**18
    print("kappa_star in", lo*scale//1, -(-hi*scale//1), "times 1e-18")
    assert F(11864, 10000) < lo < hi < F(11865, 10000)
    return 2/ellipk(.25)


def radial_check():
    # Independent Laplace integration of both limiting inverse profiles.
    for a in (1.23, 1.5, 2.0):
        for alpha in (2.5, 3.0):
            for s in (.35, .75, 2., 4.):
                def integrand(x):
                    return (np.exp(-s*x)*(x/a)**((alpha-1)/2)
                            *jv(alpha-1, 2*np.sqrt(a*x)))
                y = quad(integrand, 0, np.inf, epsabs=1e-11,
                         epsrel=1e-11, limit=500)[0]
                assert abs(y - s**(-alpha)*np.exp(-a/s)) < 3e-10
    print("Laplace / Bessel checks: 24 passed")


def products(kappa):
    # Substitution v^2=1+3 sin^2(theta) removes both endpoint singularities.
    a = 1.5
    def potential(x):
        def value(t):
            v = np.sqrt(1+3*np.sin(t)**2)
            return (a/pi)*np.log(abs((x+v)/(x-v)))/v
        at = np.arcsin(np.sqrt((x*x-1)/3))
        return quad(value, 0, pi/2, points=[at], epsabs=2e-10,
                    epsrel=2e-10, limit=500)[0]
    for x in (1.05, 1.2, 1.5, 1.7, 1.95):
        assert abs(potential(x)-a/kappa) < 2e-8
    print("constant-potential checks: 5 passed")
    # Jacobi dn in reverse order gives the same quantile distribution.
    K = ellipk(.75)
    mass = a*K/(2*pi)
    pts = np.linspace(.99, 2.01, 1001) + .005j
    test = np.array([.35, 1., .5+.7j, .15-1j, 1.5-2j])
    for L in (64, 128, 256, 512, 1024):
        count = floor(L*mass)
        nodes = 2*ellipj(K*(np.arange(count)+.5)/count, .75)[2]
        rates = np.sum(np.log(np.abs((pts[:, None]+nodes) /
                                      (pts[:, None]-nodes))), axis=1)/L
        z = test[:, None]*L
        prod = np.prod((z-nodes)/(z+nodes), axis=1)
        err = np.max(np.abs(prod-np.exp(-a/test)))
        print(f"L={L:4d}  nodes={count:3d}  sampled min rate="
              f"{rates.min():.7f}  max point error={err:.6g}")
        assert rates.min() > 1.10 and err < 3/L


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    kappa = constant()
    radial_check()
    products(kappa)
