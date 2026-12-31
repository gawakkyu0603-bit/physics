"""PC-91581. Exact check in Python 3.10 or later, standard library."""
from fractions import Fraction as F
from math import prod
from collections import defaultdict
from itertools import product


def codes(m):
    # Extend a subspace in the previous hyperplane by one coset, or stay in it.
    if m == 0:
        yield (0,)
        return
    h = 1 << (m - 1)
    for c in codes(m-1):
        yield c
        for b in range(h):
            if all((b ^ a) >= b for a in c):
                yield c + tuple(h + (b ^ a) for a in c)


def table(m, laws):
    assert len(laws) == m and all(sum(p) == 6 and min(p) >= 0 for p in laws)
    assert all(sum(i*i for i in p) <= 18 for p in laws)
    a = range(1 << m)
    bits = [[(e >> i) & 1 for i in range(m)] for e in a]
    # Local order I,X,Z,Y. Keep the common denominator 6^m outside the sums.
    mass = [[prod(p[u+2*v] for p,u,v in zip(laws,bits[e],bits[f]))
             for f in a] for e in a]
    fourier = [[prod(p[u] + (-1)**v*p[u+2]
                       for p,u,v in zip(laws,bits[e],bits[w]))
                for e in a] for w in a]
    reveals = [(i-x+z-y)**2 for i,x,z,y in laws]
    rho = [prod(t if b else 36-t for t,b in zip(reveals,bits[j])) for j in a]
    return mass, fourier, rho


def test(m, c, data, strict):
    mass, fourier, rho = data
    a = range(1 << m)
    syndrome = [min(e ^ b for b in c) for e in a]
    phase = [tuple((f & w).bit_count() % 2 for w in c) for f in a]
    q, classes = defaultdict(int), defaultdict(int)
    for e, f in product(a, repeat=2):
        s = syndrome[e]
        q[s] += mass[e][f]
        classes[s,e,phase[f]] += mass[e][f]
    assert sum(q.values()) == 6**m
    direct = len(c) * sum(F(h*h, q[s]) for (s,e,g),h in classes.items() if h)
    assert direct <= 6**m
    if strict:
        coordinate = 1 << sum(1 for i in range(m) if (1 << i) in c)
        assert (direct == 6**m) == (coordinate == len(c))
    total = 0
    for w in c:
        t = sum(F(fourier[w][e]**2,q[syndrome[e]]) for e in a if q[syndrome[e]])
        bound = sum(F(rho[j],sum((u & j)==0 for u in c)) for j in a if not w & j)
        assert t * 6**m <= bound
        total += t
    assert direct == total
    return sum(v == 0 for v in q.values())


for m in range(1,6):
    A,B,C,D = (4,1,1,0),(3,0,3,0),(0,4,1,1),(2,1,2,1)
    cases = [(A,)*m,(C,)*m,(B,)*m,tuple((B,A,C)[i%3] for i in range(m)),
             tuple((A,C,D)[i%3] for i in range(m))]
    pool = [c for c in codes(m) if len(c)>1]
    assert len(pool)==len(set(map(frozenset,pool)))==[1,4,15,66,373][m-1]
    z = 0
    for j,laws in enumerate(cases):
        data = table(m,laws)
        for c in pool:
            z += test(m,c,data,j<=1)
    print("m",m,"codes",len(pool),"cases",len(cases)*len(pool),"null syndromes",z)
