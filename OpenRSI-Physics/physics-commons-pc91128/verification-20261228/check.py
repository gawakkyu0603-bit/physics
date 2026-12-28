"""Finite checks of constants and identities. No approximation of the limiting penalty."""
from fractions import Fraction as F
from itertools import product, combinations
core = 1-F(1,8)
other = 1-F(1,8)/core
gain = other*((64-8)**2-(8+2)**2)-(1-other)*128**2
assert core==F(7,8) and other==F(6,7) and gain==F(1832,7)
# Exact small tests of the tail formula, equal side moment identity, and the
# discrete Hardy constant rounded upwards to 12.
count = 0
for x,y in product([0,1,16,64,100,127,128,129,512], repeat=2):
    d=abs(x-y)
    assert 128**2-min(d*d,128**2)==max(128**2-d*d,0)
    assert x*x+y*y-(x-y)**2==2*x*y
    count+=1
for step in product([-1,0,1], repeat=9):
    left=sum(2**j*sum(step[j:])**2 for j in range(len(step)))
    right=sum(2**j*step[j]**2 for j in range(len(step)))
    assert left<=12*right
    count+=1
# Annuli of unit mass in normalized area coordinate, fixed size n.
# The disk occupies [0,n]. Excess moment over the disk is at least m^2.
for n in range(1,8):
    for ix in combinations(range(2*n),n):
        m=sum(j>=n for j in ix)
        excess=sum(2*j+1 for j in ix)-n*n
        assert excess>=2*m*m
        count+=1
print("Guaranteed replacement gain",gain)
print("Exact finite tests",count)
