"""Rational upper bounds used in the PC-91131 moment estimate."""
from fractions import Fraction as Q


def require(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def expo(x):
    # exp(x), for 0 < x <= 4. Sum through degree 24.
    require(0 < x <= 4)
    s = term = Q(1)
    for i in range(1, 25):
        term *= x/i
        s += term
    return s, s + term*x/25/(1-x/26)


def sinh(x):
    low, high = expo(x)
    return (low-1/low)/2, (high-1/high)/2


a, b, c = Q(19,20), Q(21,20), Q(2)
for x, bound in [(a,387), (b,350), (c,136)]:
    require(1000/expo(x)[0] < bound)
for x, bound in [(a,1100), (b,1254)]:
    require(1000*sinh(x)[1] < bound)
for x, y, bound in [(c,2*c,133), (b,c+b,120), (a,c,304)]:
    require(1000*sinh(x)[1]/sinh(y)[0] < bound)

q = Q(136,1000)
full = Q(1,2) + 2*q/(1-q)
require(full < Q(82,100))
print("Full annulus", full)
# The entries d, h, j, v bound 2-s from below, and sinh(s),
# sinh(2-s)/sinh(4-s), exp(-(2-s)) from above.
for d, h, j, v in [(b,1100,133,350), (a,1254,120,387)]:
    h, j, v = (Q(t,1000) for t in (h,j,v))
    t = Q(1,2) + (2+h/d)*j + 2*q*q/(1-q)
    t += sum(v**k/(2*k*d) for k in (2,3,4)) + v**5/(10*d*(1-v))
    require(t < Q(996,1000))
    print("First passage", t)
v = Q(350,1000)
osc = 2*(Q(304,1000) + v*v/(1-v))
require(osc < Q(985,1000))
print("Blaschke pole oscillation", osc)
