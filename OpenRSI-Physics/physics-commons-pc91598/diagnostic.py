"""Finite Fourier sections for the regular mode. Floating point only."""
from math import pi
import numpy as np
from scipy.special import jn_zeros, zeta
from scipy.optimize import brentq
from scipy.linalg import solve
from threadpoolctl import threadpool_limits

def d_plus_one(t, m):
    # Bessel power series normalized to constant term one.
    term = np.ones_like(m, dtype=float)
    value = term.copy()
    derivative = np.zeros_like(term)
    for i in range(1, 20):
        term *= -t / (4*i*(m+i))
        value += term
        derivative += 2*i*term
    return m+1+derivative/value

def regular(k, cutoff):
    # Rotate to sign(cos K theta), real Fourier coefficients.
    j = np.r_[np.arange(-cutoff, 0), np.arange(1, cutoff+1)]
    def coeff(m):
        n = np.abs(m)
        return np.where(n%2, 2*(1-n%4+1)/(pi*np.maximum(n, 1)), 0.)
    g = coeff(j)
    A = coeff(j[:, None]-j[None, :])
    m = np.abs(1+k*j)
    def schur(t):
        D = A.copy()
        D.flat[::D.shape[0]+1] = d_plus_one(t, m)
        return d_plus_one(t, np.array([1]))[0] - g @ solve(D, g, assume_a='pos')
    return brentq(schur, 5., 5.9, xtol=1e-14)

X = jn_zeros(0, 1)[0]**2
A = 7*zeta(3, 1)/pi**2
target = 2*A*A/X-pi**2/6
print("predicted second coefficient %.6f" % target)
print("K  scaled remainder with cutoffs 192 and 512")
with threadpool_limits(limits=1):
    for k in [16, 32, 64, 128, 256, 512]:
        a, b = [(X-regular(k, n)-2*A/k)*k*k for n in [192, 512]]
        print("%3d %.6f %.6f" % (k, a, b))
assert abs(b-target)<0.03
