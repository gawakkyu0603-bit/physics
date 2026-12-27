"""Elementary finite checks for PC-91121. Run with assertions enabled."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial

def subsets(t):
    for j in range(len(t)+1):
        yield from combinations(t,j)

def interaction(t):
    if len(t)>3:
        return 0
    return sum((i+1)**2 for i in t)+len(t)**2

base=tuple(range(10))
obs={t:sum(map(interaction,subsets(t))) for t in subsets(base)}
def coeff(t):
    return sum((-1)**(len(t)-len(s))*obs[s] for s in subsets(t))
for t in obs:
    assert coeff(t)==interaction(t)
    assert sum(coeff(s) for s in subsets(t) if len(s)<=3)==obs[t]
print("Exact alternating differences and order-three recovery on 1024 lists.")

# The force bound can be applied to all componentwise errors by the
# triangle inequality. Check the combinatorial envelope for finite sizes.
count=0
for n in range(2,81):
    for m in range(1,n):
        assert sum(comb(n-1,k)*2**k for k in range(m+1)) <= (m+1)*(2*n)**m
        count+=1
print("Subset bound checks",count)

# The mixed dissipation term is bounded by delta*P*||u||*||g||.
# Check a convenient strictly positive choice of the 2 by 2 margin.
checks=0
for gamma in (F(1,17),F(1),F(73)):
    for i in range(20):
        lam=F(1,2**i)
        gap=lam/(1+lam)
        for j in range(20):
            P=F(2**j)
            delta=min(F(1,2),gamma*gap/(4*(1+P**2)))
            a=delta*gap
            b=gamma-delta
            d=delta*P/2
            assert a>0 and b>0 and (a/2)*(b/2)>d*d
            checks+=1
print("Positive dissipation margins",checks)
print("These checks do not simulate training or kinetic relaxation.")
