"""High-precision secular roots from Kundu et al. and a saddle-point Dirac-load check."""
from decimal import Decimal as D, getcontext
from math import cos, pi, sqrt
import numpy as np
from scipy.special import zeta

getcontext().prec = 55
DECIMAL_PI = D("3.14159265358979323846264338327950288419716939937510582097494")


def secular_check(beta, count=12):
    lam = [(m * DECIMAL_PI)**2 for m in range(1, 2*count, 2)]
    d = [x**beta for x in lam]
    load = [x**(beta-1) for x in lam]
    terms = []
    for left, right in zip(d, d[1:]):
        for _ in range(155):
            root = (left+right)/2
            resolvent = [1/(v-root) for v in d]
            if sum(resolvent)>0:
                right=root
            else:
                left=root
        root=(left+right)/2
        row=[1/(v-root) for v in d]
        terms.append(sum(x*y for x,y in zip(load,row))**2 / (root*sum(x*x for x in row)))
    first=8*sum(x**(beta-2) for x in lam)
    observed=first-8*sum(terms)
    expected=8*sum(1/x for x in lam)**2 / sum(1/v for v in d)
    error=abs(observed-expected)
    assert error<D("1e-42")
    two_beta=2*float(beta)
    infinite=1/(8*(1-2**(-two_beta))*zeta(two_beta)*pi**(-two_beta))
    print(f"beta {beta} cutoff {observed:.15f} secular error {error:.2e} infinite {infinite:.15f}")


def dirac_check():
    modes=14
    diagonal=[0.0]+[(pi*m)**1.5 for m in range(1,modes+1)]
    def basis(x):
        return [1.0]+[sqrt(2)*cos(pi*m*x) for m in range(1,modes+1)]
    matrix=np.zeros((modes+3,modes+3))
    for m,v in enumerate(diagonal):
        matrix[m,m]=v
    for m,(v0,v1) in enumerate(zip(basis(0),basis(1))):
        matrix[m,modes+1]=matrix[modes+1,m]=v0
        matrix[m,modes+2]=matrix[modes+2,m]=v1
    def response(x,y):
        sol=np.linalg.solve(matrix,basis(y)+[0,0])
        return sum(cc*sol[m] for m,cc in enumerate(basis(x)))
    def proj(x,y):
        c=lambda m,z:cos(m*pi*z)
        w=lambda m:1/diagonal[m]
        mo=range(1,modes+1,2)
        me=range(2,modes+1,2)
        a=sum(w(m)*(c(m,x)-1)*(c(m,y)-1) for m in me)
        b=sum(w(m)*c(m,x)*c(m,y) for m in mo)
        ex=sum(w(m)*c(m,x) for m in mo)
        ey=sum(w(m)*c(m,y) for m in mo)
        return 2*(a+b-ex*ey/sum(w(m) for m in mo))
    pts=[0,.17,.5,.83,1]
    err=max(abs(response(x,y)-proj(x,y)) for x in pts for y in pts)
    assert err<2e-14
    mid=8*2**(-1.5)*(1-2**(-1.5))*zeta(1.5)/pi**1.5
    print(f"Dirac kernel {modes} modes, max error {err:.2e}, exact infinite midpoint {mid:.15f}")


for exponent in ("0.501","0.75","1.0","1.28","1.499"):
    secular_check(D(exponent))
dirac_check()
