"""Independent exact list and signal checks for the five-source example.

Run python -B five.py. Reduce powers of u modulo u^3+2u^2-53u-90.
Certify strict signs with rational intervals at the selected root.
"""
from fractions import Fraction as Q
from math import comb, prod

if not __debug__:
    raise RuntimeError("Enable assertions")

def polynomial(q):
    return q**3+2*q**2-53*q-90

lo, hi = Q(715,100), Q(716,100)
assert polynomial(lo) < 0 < polynomial(hi)
assert 3*lo**2+4*lo > 53
for _ in range(128):
    mid = (lo+hi)/2
    if polynomial(mid) < 0:
        lo = mid
    else:
        hi = mid


class Elem:
    def __init__(self, a):
        self.c = a if isinstance(a, tuple) else (Q(a), Q(0), Q(0))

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
        p = [Q(0)]*5
        for i, u in enumerate(self.c):
            for j, v in enumerate(elt(b).c):
                p[i+j] += u*v
        for j in (4,3):
            p[j-1] -= 2*p[j]
            p[j-2] += 53*p[j]
            p[j-3] += 90*p[j]
        return Elem(tuple(p[:3]))

    __rmul__ = __mul__

    def __eq__(self, b):
        return self.c == elt(b).c

    def positive(self):
        return sum(u*(lo if u >= 0 else hi)**j for j,u in enumerate(self.c)) > 0


def elt(a):
    return a if isinstance(a, Elem) else Elem(a)


u = Elem((0,1,0))
def inverse(a):
    # 1/(a-u) by the polynomial difference quotient.
    result = (a*a+a*u+u*u+2*(a+u)-53)*Q(1,polynomial(a))
    assert (a-u)*result == 1
    return result

x = 1-6*inverse(2)
y = (u-9)*inverse(-3)
v = u*(1+u)*inverse(8)
assert (x-1)*(u-2)==6 and (u+3)*y==9-u and (8-u)*v==u*(u+1)
assert (x-Q(215,100)).positive() and (Q(217,100)-x).positive()
assert (y-Q(17,100)).positive() and (Q(1,5)-y).positive()
assert (v-u*u).positive()
A = [elt(1), -u, v]
B = [comb(3,j)*prod(3+y-k for k in range(j))*prod(k-y for k in range(j+1,4))
     for j in range(4)]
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
    assert len(weights) == 6 and weights[2 if weights is M else 1] == 0
    assert all(t.positive() for j,t in enumerate(weights) if j != (2 if weights is M else 1))
assert sum(M) == sum(N) == sum(A)*sum(B)
assert convolution(M,M[::-1]) == convolution(N,N[::-1])
print("Two positive five-site lists, all grouped pair weights identical")

m = list(moments(M,5+x+y))
n = list(moments(N,5+x-y))
reflected = [(-1)**j*t for j,t in enumerate(n)]
assert m[1] == n[1] == 0
p,q = first_difference(m,n),first_difference(m,reflected)
assert (p,q) == (7,5)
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
assert order == 12 > 2*5
# Direct check against the leading moment identity with raw masses
# and doubled positions in m,n.
lhs = (a[6]-b[6])*2**13
rhs = sum(M)*comb(12,p)*(2-2**p)*(2-2**q)*(m[p]-n[p])*(m[q]+n[q])
assert lhs == rhs
print("First different even triple moment on equal legs",order)
