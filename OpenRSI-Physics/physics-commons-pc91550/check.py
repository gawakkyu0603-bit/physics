"""Rational check of a two-atom lower bound for PC-91550. Standard Python."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions are required.")


def exp_bounds(x):
    assert 0 <= x < 5
    n = 46
    term = total = Q(1)
    for j in range(1,n+1):
        term *= x/j
        total += term
    return total, total + term*x/(n+1)/(1-x/(n+2))


a = Q("0.31546")
b = 1-a
D = Q("1.62909")


def characteristic(k):
    c = (k-2*a)*(k-2*b)
    l,h = exp_bounds(2*k*D)
    return c-4*a*b/l, c-4*a*b/h


def contribution(x,y):
    # q = (k-2a)/(2a), beta=q*exp(kD). The state is proportional
    # to exp(-k|s|) + beta exp(-k|s-D|).
    u,v = x/(2*a)-1, y/(2*a)-1
    assert u*v > 0
    l,h = min(u*u,v*v),max(u*u,v*v)
    p = [2*(1/t+D)*q for t in (x,y) for q in (u,v)]
    low = (1+l*exp_bounds(2*x*D)[0])/y + min(p)
    high = (1+h*exp_bounds(2*y*D)[1])/x + max(p)
    assert 0 < low <= high
    return (1+u)**2/exp_bounds(2*y)[1]/high, (1+v)**2/exp_bounds(2*x)[0]/low


x,y = Q(".374653085547"),Q(".374653085548")
z,w = Q("1.381830064882"),Q("1.381830064883")
assert characteristic(x)[0] > 0 > characteristic(y)[1]
assert characteristic(z)[1] < 0 < characteristic(w)[0]
l,h = contribution(x,y)
u,v = contribution(z,w)
assert Q(".2518279928") < l+u < h+v < Q(".2518279929")
assert Q(".0569650") < (1-2*y)*l+(1-2*w)*v
assert (1-2*x)*h+(1-2*z)*u < Q(".0569651")
print("0.2518279928 < J < 0.2518279929")
print("0.0569650 < dilation derivative < 0.0569651")
print("Exact doublet check passed.")
