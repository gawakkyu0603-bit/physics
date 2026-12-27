# SPDX-License-Identifier: Apache-2.0
"""Finite rational upper sums for the PC-90983 exterior moments."""
from fractions import Fraction as F
from math import factorial
# exp(-h/2) lies between adjacent Taylor sums.
h=F(1,32)
a=sum((-h/2)**k/factorial(k) for k in range(8))
b=a+(h/2)**8/factorial(8)
s0=s1=F(0); up=lo=F(1)
for i in range(32*32):
    u,higher=h*i,h*(i+1)
    q=higher*(higher+4)/(higher**2+(higher+4)**2)
    s0+=2*q*(up-lo*a)
    s1+=2*q*((u+2)*up-(higher+2)*lo*a)
    up*=b
    lo*=a
s0+=up
s1+=34*up
assert s0<F(479,1000) and s1<F(1413,1000)
print(float(s0),float(s1))
