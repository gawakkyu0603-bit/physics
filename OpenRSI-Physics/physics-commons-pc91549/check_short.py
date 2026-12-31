"""Exact rational checks of the finite inequalities in short.md (Python 3.9+)."""
from fractions import Fraction as F
from math import factorial

def lower_exp(x,n=100):
    return sum(F(x)**j/factorial(j) for j in range(n+1))

if not __debug__:
    raise RuntimeError("Run without -O to keep the rational tests enabled")
assert F(87,100)**2>F(3,4)
z=F(13,3)
assert 3*(1-z/(lower_exp(z)-1))>F("2.8")
assert 1-F(".5")/(F(".235")*F("2.8"))>F(".238")
assert F(".119")*F(".8")>F(".086")
assert F(".64")*F("1.9")-F(".6")>F(".6")
assert F(".6")*F("2.8")>F(".2")
grid=list(map(F,".2 .25 .35 .5 .65 .8 .9".split()))
for c,e in zip(grid,grid[1:]):
    l=c-F(".021")/(1-e)-F(".043")*e**2
    j=F(".021")+(F(".043")*e**2)**2
    lb=min(l*l*(1-e**2)-j,l*l*(1-F(".881")*e**2)-F(".086")*e**3-j)
    print("b interval",c,e,"strict rational lower certificate",lb)
    assert l>0 and lb>F(".003")

assert 100*2**6*500**3*2/lower_exp(75)<F("1e-8")*F(".01")**4
assert F(3,2)**6*500/lower_exp(125)<F(".5")
assert 24*20*7/lower_exp(18)<F(".0001")
assert 20*20*40**2/(6*lower_exp(38))<F(".0001")
assert (F(".9")-F(1)/F("3.8")-F(".001"))/F("1.001")>F(".63")
assert -F("1.001")+2*F(".63")*F(".899")-F(".001")*F("1.01")**2-F(".051")*F("1.001")>0
print("short time and large rate inequalities passed")

