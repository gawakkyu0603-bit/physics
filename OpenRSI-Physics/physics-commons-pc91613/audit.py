# SPDX-License-Identifier: Apache-2.0
"""Finite checks for the bounds and normalizations. Not a distillation test."""
from fractions import Fraction as Q
from math import comb
from itertools import product


def require(value):
    if not value:
        raise ArithmeticError("bound failed")


def upward(x):
    return -(-x.numerator // x.denominator)


# In the failure bound e > 8/3, e < 25/9 and 17^6 < (8/3)^50.
e0 = sum((Q(1, m) for m in [1, 1, 2, 6, 24]), Q())
require(Q(8,3) < e0 and e0 + Q(1,120)*Q(6,5) < Q(25,9))
base = 17**6 * Q(3,8)**50
require(base < 1 and Q(5,6)**9 + Q(3,4)**9 + base**3 + Q(1,4) < 1)
require(80**2 >= 64*96 and 160*(2*3+128*2) <= 42000)
print("Exponential tails, net, moment and trace constants passed")

count = 0
for d, s in product((3,4,7,11,19,32,87,400), (2,3,4,5,9,20,50,400)):
    grid = {Q(i, 128) for i in range(65)}
    grid.update(Q(1,s) + Q(i,1000000) for i in (-1,0,1))
    for t in sorted(x for x in grid if 0 <= x <= Q(1,2)):
        p = max(Q(), (s*t-1)/(s-t))
        q = max(Q(), t-Q(1,s))
        require(q <= p <= Q(4,3)*q and p <= t)
        if s < d and p:
            u = (d*p+1)/(d+p)
            require(p <= u <= t and (d*u-1)/(d-u) == p)
        for tau, param in [(t/(1-t),t),(2*p,p)]:
            r = min(d, max(1, upward(d*tau)))
            a = max(1,d*param)
            require(a <= r <= 3*a)
            require(42000**2 * r*a >= (160*(2*r+128*d*tau))**2)
        count += 1
print("Input size, twirling and gap parameter cases", count)

count = 0
for k in range(1,10):
    for j in range(65):
        p = Q(j,128)
        target = ((3+2*p)**k-(3-2*p)**k)/2
        cost = sum(comb(k,i) * (2*p)**i * 3**(k-i) for i in range(1,k+1,2))
        require(target == cost and 2*p <= cost <= 2*k*4**(k-1)*p)
        tau = (((1+p)/(1-p))**k - 1)/2
        require(p <= tau <= (3**k-1)*p)
        count += 1
print("Odd subset costs and growth tests", count)
