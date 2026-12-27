"""PC-91128. Local Hessian and prefactor checks, not a computation of M."""
from fractions import Fraction as F
import numpy as np
from numpy.polynomial.legendre import leggauss
from math import pi

# Angular mean of (1+t cos(4 theta))^(2/3) raised to 3/2.
h2 = F(2,3)*F(-1,3)/2/2
assert h2 == -F(1,18) and h2*F(3,2) == -F(1,12)
assert 2*F(15,4)**2 == F(225,8)
# Weighted angular norm for the weak lower bracket in Section 7
# |a-b|^2 <= 2(a^2+b^2) and |a| <= (1+a^2)/2.
assert 2*(2+1+F(1,2)) == 7
print("Stretch, Gaussian volume and mesh error coefficients agree.")

def sample(n):
    v,w = leggauss(n)
    theta = np.arange(4*n)*2*pi/(4*n)
    h = 2*pi/len(theta)
    u = np.exp(1j*theta)
    c = np.cos(4*theta)

    def disk(r,a,t):
        # Radius from the area coordinate, giving constant total area.
        r2 = r*r + 2*r*a*t*c
        wt = h*r2[:,None]*w/4
        z = u[:,None]*np.sqrt(r2[:,None]*(v+1)/2)
        assert abs(wt.sum()-pi*r*r) < 1e-12
        return z.ravel(),wt.ravel()

    def polar(z):
        d2 = abs(z)**2
        assert np.min(d2)>0
        return d2/rho**2,(z**4).real/d2**2

    def interaction(t):
        x,X = disk(r,a,t)
        y,Y = disk(s,b,t)
        z = x[:,None]-y
        D,C = polar(z)
        return np.sum((X[:,None]*Y)*np.exp(-D/(1+t*C)**(2/3)))

    def p(r,s):
        y,Y = disk(s,0,0)
        D,C = polar(r-y)
        return np.sum(Y*(2/3)*D*C*np.exp(-D))

    # Compare the shape-dependent coefficients, so the rearranged terms cancel.
    for r,s,rho,a,b in [(0.73,0.29,0.7,0.15,-0.09),(0.37,0.81,0.65,-0.18,0.24),
                         (0.72,0.45,0.51,0.12,0.10)]:
        G = np.exp(-(abs(r-s*u)/rho)**2)
        g1,g4 = (h*np.sum(G*np.cos(j*theta)) for j in (1,4))
        assert 0<g4<g1
        analytic = pi*r*s*(g1*(a*a+b*b)-2*g4*a*b)/2-pi*(r*p(r,s)*a+s*p(s,r)*b)
        t = 0.003
        shifted = interaction(t)+interaction(-t)
        a=b=0.0
        direct = (interaction(t)+interaction(-t)-shifted)/(2*t*t)
        print(f"n={n} r={r:.2f} s={s:.2f}  formula={analytic:.6f}  quadrature={direct:.6f}")
        assert abs(direct-analytic)<1e-5

if __name__=='__main__':
    assert __debug__
    for order in (10,14):
        sample(order)
    print("Finite local tests only. No search over fault shapes or evaluation of the limiting penalty.")
