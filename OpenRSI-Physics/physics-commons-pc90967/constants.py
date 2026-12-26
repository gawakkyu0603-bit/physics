# SPDX-License-Identifier: Apache-2.0
"""Rational checks for the numerical inequalities in proof.md."""
from fractions import Fraction as R
from math import factorial

def check(v):
    if not v:
        raise ValueError("inequality failed")

def exp(x):
    """Lower and upper bounds for exp(x), x nonnegative."""
    x = R(x)
    check(0 <= x <= 40)
    n = 144
    s = sum(x**k / factorial(k) for k in range(n+1))
    return s, s + x**n / factorial(n) * x / (n+1-x)

for m, x, odds, z, low, high in [
        (32, R(1), R('1.62'), R('.65'), 12, R('5.135')),
        (512, R('4.2'), R('4.29'), R(4), 113, R(112))]:
    a = m-1
    el, eu = exp(x)
    check(a*(exp(x/a)[1]-1)/(1-1/el) < odds)
    r = odds/(1+odds)*(1-1/eu)
    check(r/(1-r) < z)
    check(a*(1/x-1/(el-1)) > low > high >= 4*z+6*z*z)
    print("early OK", m, x)

check(exp(R('37.44')/6)[0] > 512)
check(exp(R(6))[1] < 512)
for i, row in enumerate([
    ('4.2','5','7/60','1.29','1.03',60,'.81','.79','.015'),
    ('5','9','1/5','1.60','1.03',103,'.88','.62','.05'),
    ('9','37.44','3/4','16.3','1.05',384,'.95','.37','.27')
]):
    a,b,alpha,c,D,k,low,hi1,hi2 = map(R,row)
    k = int(k)
    check(k-1 < alpha*512 <= k)
    check(1/((1-alpha)*(1-alpha-R(1,512))) < c)
    em = 1/exp(a)[0]
    check((exp(b/511)[1]-1)/(b/511)/(1-em) < D)
    q = 1/(1+D*b)
    z = k*q
    check(z > 9)
    check((1-em)*(1-2*c*D*a*em-(1+z)/exp(z)[0]) > low)
    check(c*a*(1+2*D*a)*em < hi1)
    tail = b*z*z*((1-q)**(k-1) if i<2 else 1/exp(z-q)[0])
    check(tail < hi2)
    check(hi1 + hi2 < low)
    print("middle OK", i+1)

check(exp(R('20.8')/6)[0] > 32)
check(exp(R(6)/6)[1] < 32)
check(1-1/R(32)**6 > R('.99'))
check(R(32,62) + 6/(32*R('.99')) < R('.706'))
check((1+R('20.8')*32**2)*(1+R('20.8'))/32**4 < R('.45'))
print("late OK")
