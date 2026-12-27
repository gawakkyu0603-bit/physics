# SPDX-License-Identifier: Apache-2.0
"""Exact checks of auxiliary identities in PC-91064. Python 3 standard library."""
from fractions import Fraction as F
from math import comb, ceil


def primitive(k, b, z):
    return sum(comb(2*k, i) * (-b*b)**(2*k-i) * z**(2*i+1) / (2*i+1)
               for i in range(2*k+1))


count = 0
for i in range(1, 51):
    s = F(i, 53)
    # Trial smooth profile in the signed s coordinate
    def f(x):
        return F(1, 2)+x/8-x*x/16+x**3/40+x**4/19-x**5/37

    def df(x):
        return F(1, 8)-x/8+3*x*x/40+4*x**3/19-5*x**4/37
    even, odd = (f(s)+f(-s))/2, (f(s)-f(-s))/2
    de, do = (df(s)-df(-s))/2, (df(s)+df(-s))/2
    m2, b3 = de/(2*s), (do-odd/s)/(2*s*s)
    m0, b1 = even-m2*s*s, odd/s-b3*s*s
    for sign in [-1, 1]:
        x = sign*s
        assert m0+b1*x+m2*x*x+b3*x**3 == f(x)
        assert b1+2*m2*x+3*b3*x*x == df(x)
        b = b1*x+b3*x**3
        for k in range(1, 5):
            ak = primitive(k, F(1), F(1))
            assert ak > 0 and primitive(k, b, b) == ak*b**(4*k+1)
            for e in [F(1, 29), F(-1, 91)]:
                change = primitive(k, b, b+e)-primitive(k, b, b)
                assert 0 <= change/e <= abs(e)**(2*k)*(2*abs(b)+abs(e))**(2*k)
                count += 1
print("PASS 100 signed value/slope matches and", count, "selector perturbations")

for a in [F(1), F(1, 2), F(1, 10), F(1, 100)]:
    eps, kap = a/1000, a/10
    k = ceil(1/kap)
    m = 4*k+1
    d = 1+ceil(max(1/eps, 4/a))
    p = d+3*m+20
    assert 2*a-12*eps >= a > 5*kap
    assert a-3*eps > kap
    assert eps*(2*p-13) > a
    assert (2*k+1)*kap > 2 and m*kap/2 > 1
    assert 2*p-3*m-1 > d and d*eps > 1 and d*a/4 > 1
    print("PASS alpha", a, "k", k, "p", p)
