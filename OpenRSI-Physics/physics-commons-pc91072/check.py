# SPDX-License-Identifier: Apache-2.0
"""PC-91072. Rational checks only. No simulation of rare survival events."""
from fractions import Fraction as F

beta = F(3, 4)
power = 1 + 2*beta
assert F(14, 15)*(1+F(7, 8)) == 1+beta
assert 2 < power < 3
assert F(5, 2) == power

# Integrating the derivative bounds against boundary layers.
for j in range(1, 81):
    s = F(1, 4**j)
    for k in (1, 2):
        v = sum(F(1, 2**((5-2*k)*i)) for i in range(j, 100))
        assert s**k * v < 2*F(1, 2**(5*j))
    v = sum(2**i for i in range(j))
    assert s**3 * v < F(1, 2**(5*j))
print("PASS 240 boundary layer sums")

# Check per-step dyadic costs for a step of size 2**(4*k) and n=2**(8*l).
for p in map(F, ["1", "3/2", "2", "9/4", "3", "5", "10"]):
    q = max(F(1), p-beta)
    u = max(2, p)
    assert q < u and 4*(u-q) >= 2
    for k in range(1, 41):
        # Sum (n/i)^(p/2) over geometric bins i in (2**(8*(b-1)),2**(8*b)].
        # Use bins of width eight in log base two to keep all powers integral.
        cost = F(0)
        for l in range(k):
            bound = sum(2**(8*b+int(4*p)*(l-b)) for b in range(l+1))
            cost += bound * 2**(int(4*q)*(k-l))
        assert cost <= 4*(1+k if p == 2 else 1)*2**int(4*k*u)
print("PASS 280 geometric tail comparisons")

# In the planar upper half-space y>0 take independent coordinates.
# Both have variance 1/2. The horizontal one has zero mean and is lazy.
# Vertically, 1-r**y solves the killed recurrence and tends to 1.
# Here p=1, phi=sqrt(2/pi) sin(theta), V(x)=2y/sqrt(pi).
# The prediction is pi*(2y/sqrt(pi))*(2m/sqrt(pi))=4ym.
for j in range(3, 43):
    m = F(1, 2**j)
    up = (F(1, 2)+m*m+m)/2
    down = up-m
    stay = 1-up-down
    assert min(up, down, stay)>0 and up+down-m*m==F(1, 2)
    r = down/up
    for y in range(1, 9):
        s = 1-r**y
        assert s == up*(1-r**(y+1))+stay*s+down*(1-r**(y-1))
        assert 0 < 1-s/(4*y*m) <= (2*y+1)*m
print("PASS 320 half-space recurrence and small-drift comparisons")
