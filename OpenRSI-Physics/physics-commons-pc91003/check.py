"""Exact finite certificates for PC-91003. Python 3.10+, standard library."""
from collections import Counter
from functools import cache
from fractions import Fraction as F
from itertools import combinations, product
from math import comb

def require(ok):
    if not ok:
        raise ArithmeticError('certificate failed')

def scalar():
    a, b = F(141421356,10**8), F(173205080,10**8)
    step = F(1,10**8)
    require(a*a < 2 < (a+step)**2 and b*b < 3 < (b+step)**2)
    m = lambda x,y: (9*(3+6*x)/7-3-6*y)/2
    ml,mh = m(a,b+step),m(a+step,b)
    gl = 1/(3*(b+step)*(3+b+step))-mh/27
    gh = 1/(3*b*(3+b))-ml/27
    lo,hi = F(687242,10**6), F(687244,10**6)
    require(lo < ml < mh < hi)
    require(F(15216,10**6) < gl < gh < F(15217,10**6))
    dl = ml/81 - (3+2*(b+step))/(6*b**3*(3+b)**2)
    dh = mh/81 - (3+2*b)/(6*(b+step)**3*(3+b+step)**2)
    require(-775 < 10**6*dl < 10**6*dh < -774)
    # Quotient in descending powers after removal of (s-sqrt(3))^2
    il,ih = 9*dl,9*dh
    jl,jh = 27*dl+2*(b+step)*il,27*dh+2*b*ih
    kl = 9*(gl-3*dh)+2*(b+step)*jl-3*ih
    require(il > -F(7,1000) and -F(46,1000) < jl < jh < 0 and kl > 0)
    require(lo - 9*F(46,1000)-27*F(7,1000) > F(84,1000))
    require(b+step < F(1733,1000))
    require(486*F(4733,1000)**2 < 150000*F(84,1000))
    require(gl - 6*F(775,10**6) > F(1,100) > F(36,150000))
    # Integer coefficients in ascending powers of s.
    poly = [3*687242,687242-3000000]+[0]*8
    for j,q in enumerate([15216+170,470,-558,62]):
        for h in range(j+1):
            c = q*comb(j,h)*(-2)**(j-h)
            poly[2+2*h] += 27*c
            poly[3+2*h] += 9*c
    # Clear denominators in (1+z)^9 P((i+(i+1)z)/(10(1+z))).
    least = None
    for i in range(30):
        co = [0]*10
        for j,v in enumerate(poly):
            for k in range(j+1):
                for l in range(10-j):
                    co[k+l] += (v*10**(9-j)*comb(j,k)*i**(j-k)
                                *(i+1)**k*comb(9-j,l))
        require(min(co)>0)
        least = min(co) if least is None else min(least,min(co))
    require(least==2255730468750)
    print('scalar certificate: least of 300 coefficients',least)

def phi(t):
    return t*(t+1)

def inspect(pairs,triples):
    # Three pairs through the root. Other sets meet the six in 2 or 3.
    base = [(0,1),(2,3),(4,5)]
    edges = set(base)
    free = [2]*6
    for block in triples+pairs:
        for i in block:
            free[i] -= 1
            if free[i]<0:
                return None
        for edge in combinations(block,2):
            if edge in edges:
                return None
            edges.add(edge)
    e = [5-sum(i in edge for edge in edges) for i in range(6)]
    r = sum(e)
    weight = lambda block: sum(e[i] for i in block)
    total = (19*r-2*sum(t*t for t in e)+sum(weight(p)**2 for p in base)
             +sum(phi(weight(t)) for t in triples))
    slots = list(pairs)+[(i,) for i,n in enumerate(free) for _ in range(2*n)]
    require(sum(map(len,slots))==r)
    # Enumerate groups of distinct slot indices and price each group.
    costs = [[] for _ in slots]
    for size in (1,2,3):
        for group in combinations(range(len(slots)),size):
            members = [i for j in group for i in slots[j]]
            d = len(members)
            if len(set(members))!=d:
                continue
            charge = (3-size)*phi(d-1)-2*d*d
            charge += sum(phi(weight(slots[j])-d) for j in group if j<len(pairs))
            costs[group[0]].append((sum(1<<j for j in group),charge))
    @cache
    def opt(mask):
        if not mask:
            return 0
        j = (mask & -mask).bit_length()-1
        return min(c+opt(mask^g) for g,c in costs[j] if g&mask==g)
    return total+opt((1<<len(slots))-1)

def patterns():
    pairs = [(i,j) for i,j in combinations(range(6),2) if i//2!=j//2]
    triples = list(product((0,1),(2,3),(4,5)))
    for r in range(2,12,2):
        vals = Counter()
        for t in range(5):
            u = (24-r)//2-3*t
            if u<0 or 2*u+3*t>12:
                continue
            for a in combinations(pairs,u):
                for b in combinations(triples,t):
                    x = inspect(a,b)
                    if x is not None:
                        vals[x] += 1
        print('r',r,'records',sum(vals.values()),'min',min(vals,default=None))
        require((sum(vals.values()),min(vals,default=None)) ==
                {2:(0,None),4:(24,66),6:(40,84),8:(168,104),10:(264,112)}[r])
        require(all((62*x-12*170-470*r)*150000 > 10**6 for x in vals))

if __name__ == '__main__':
    scalar()
    patterns()
