"""Exact checks for PC-91141. Run python -B check.py with assertions enabled.

The coordinate y is the unique root in (2/5, 1/2) of
6 y**4 - 181 y**2 + 40. Arithmetic reduces powers modulo this quartic.
No irreducibility assumption is needed. Strict signs use rational bounds.
"""
from fractions import Fraction as Q
from math import comb, prod

if not __debug__:
    raise RuntimeError("Enable assertions")

def polynomial(q):
    return 6*q**4 - 181*q**2 + 40

lo, hi = Q(2, 5), Q(1, 2)
assert polynomial(lo) > 0 > polynomial(hi)
assert 24*hi**2 < 362  # derivative q*(24*q**2-362)
for _ in range(144):
    mid = (lo+hi)/2
    if polynomial(mid) > 0:
        lo = mid
    else:
        hi = mid


class Elem:
    def __init__(self, a):
        self.c = a if isinstance(a, tuple) else (Q(a), Q(0), Q(0), Q(0))

    def __add__(self, b):
        return Elem(tuple(u+v for u, v in zip(self.c, elt(b).c)))

    __radd__ = __add__

    def __neg__(self):
        return Elem(tuple(-u for u in self.c))

    def __sub__(self, b):
        return self + (-elt(b))

    def __rsub__(self, b):
        return elt(b) + (-self)

    def __mul__(self, b):
        p = [Q(0)]*7
        for i, u in enumerate(self.c):
            for j, v in enumerate(elt(b).c):
                p[i+j] += u*v
        for j in (6, 5, 4):
            p[j-2] += Q(181, 6)*p[j]
            p[j-4] -= Q(20, 3)*p[j]
        return Elem(tuple(p[:4]))

    __rmul__ = __mul__

    def __eq__(self, b):
        return self.c == elt(b).c

    def positive(self):
        return sum(u*(lo if u >= 0 else hi)**j for j,u in enumerate(self.c)) > 0


def elt(a):
    return a if isinstance(a, Elem) else Elem(a)


y = Elem((0, 1, 0, 0))
u = (101-6*y*y)*Q(1, 14)
v = 30+5*u
x = (14+2*u)*Q(1, 13)
assert 2*u*u-3*u-80 == 0 and (u-7).positive() and (Q(57,8)-u).positive()
assert (x-1)*(u-2) == 6 and y*y*(4+u) == 4*u-26
assert (x-Q(21,10)).positive() and (Q(22,10)-x).positive()
assert (y-Q(2,5)).positive() and (Q(1,2)-y).positive()

# Raw lists for the actual products have the same positive normalizer.
A = [elt(1), -u, v]
B = [comb(5,j)*prod(5+y-k for k in range(j))*prod(k-y for k in range(j+1,6))
     for j in range(6)]
assert sum(A).positive() and all(b.positive() for b in B)


def convolution(a,b):
    out = [elt(0)]*(len(a)+len(b)-1)
    for j,t in enumerate(a):
        for k,w in enumerate(b):
            out[j+k] += t*w
    return out


def moments(w, twice_shift):
    # Use doubled positions to avoid divisions. No normalization needed.
    v = w[:]
    for _ in range(17):
        yield sum(v)
        v = [t*(2*j-twice_shift) for j,t in enumerate(v)]


def first_difference(a,b):
    for j,(x0,y0) in enumerate(zip(a,b)):
        diff = x0-y0
        if diff != 0:
            assert diff.positive() or (-diff).positive()
            return j
    raise ArithmeticError("No certified difference")


M = convolution(A,B)
N = convolution(A,B[::-1])
for weights in M,N:
    assert len(weights) == 8 and weights[2] == 0
    assert all(t.positive() for j,t in enumerate(weights) if j != 2)
assert sum(M) == sum(N) == sum(A)*sum(B)
assert convolution(M,M[::-1]) == convolution(N,N[::-1])
print("Two positive seven-site lists, all grouped pair weights identical")

m = list(moments(M,7+x+y))
n = list(moments(N,7+x-y))
reflected = [(-1)**j*t for j,t in enumerate(n)]
assert m[1] == n[1] == 0
p,q = first_difference(m,n),first_difference(m,reflected)
assert (p,q) == (11,5)
print("Centered images, oriented moment orders",p,q)


def even_triple_moments(w):
    # Along equal legs, the shifts in i+j-2k cancel.
    z = {}
    for i,t in enumerate(w):
        for j,r in enumerate(w):
            for k,s in enumerate(w):
                a = (i+j-2*k)**2
                z[a] = z.get(a,elt(0)) + t*r*s
    for j in range(9):
        yield sum(t*a**j for a,t in z.items())


a,b = list(even_triple_moments(M)),list(even_triple_moments(N))
order = 2*first_difference(a,b)
assert order == 16 > 2*7
# Direct check against the leading moment identity with raw masses
# and doubled positions in m,n.
lhs = (a[8]-b[8])*2**17
rhs = sum(M)*comb(16,p)*(2-2**p)*(2-2**q)*(m[p]-n[p])*(m[q]+n[q])
assert lhs == rhs
print("First different even triple moment on equal legs",order)
