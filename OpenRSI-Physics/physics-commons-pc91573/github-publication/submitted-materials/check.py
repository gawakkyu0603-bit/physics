"""Exact Taylor calculation near the regular pentagon. Standard Python, no dependencies."""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("This proof check requires assertions enabled.")


class K:
    """a+b*sqrt(5) in the real embedding."""
    def __init__(self, a=0, b=0):
        if isinstance(a, K):
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = Q(a), Q(b)

    def __repr__(self):
        return f'({self.a} + {self.b}*sqrt(5))'

    def __neg__(self):
        return K(-self.a, -self.b)

    def __add__(self, b):
        if isinstance(b, Jet):
            return NotImplemented
        b = K(b)
        return K(self.a + b.a, self.b + b.b)
    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, Jet):
            return NotImplemented
        b = K(b)
        return K(self.a*b.a + 5*self.b*b.b, self.a*b.b + self.b*b.a)
    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, Jet):
            return NotImplemented
        b = K(b)
        d = b.a*b.a - 5*b.b*b.b
        return self*K(b.a/d, -b.b/d)

    def __rtruediv__(self, b):
        return K(b)/self

    def __eq__(self, b):
        b = K(b)
        return self.a == b.a and self.b == b.b

    def sign(self):
        a, b = self.a, self.b
        if a < 0:
            return -(-self).sign()
        if b >= 0:
            return int(bool(a or b))
        return 1 if a*a > 5*b*b else -1


N = 4
class Jet:
    """Truncated power series in t modulo t^5."""
    def __init__(self, *a):
        if isinstance(a[0], Jet):
            self.c = a[0].c
        else:
            self.c = tuple(K(x) for x in a) + (K(),)*(N+1-len(a))

    def __getitem__(self, i):
        return self.c[i]

    def __neg__(self):
        return Jet(*(-x for x in self.c))

    def __add__(self, b):
        b = Jet(b)
        return Jet(*(x + y for x,y in zip(self.c,b.c)))
    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        b = Jet(b)
        return Jet(*(sum(self[j]*b[i-j] for j in range(i+1)) for i in range(N+1)))
    __rmul__ = __mul__

    def power(self, a, init):
        a = Q(a)
        c = [K(init)]
        for i in range(1, N+1):
            c.append(sum(((a+1)*j-i)*self[j]*c[i-j] for j in range(1,i+1))/(i*self[0]))
        return Jet(*c)

    def __truediv__(self, b):
        b = Jet(b)
        return self * b.power(-1, 1/b[0])

    def __rtruediv__(self, b):
        return Jet(b)/self


R = K(0,1)
p = (1+R)/2
s0 = 2/R
x = Jet(p/2,1)
y2 = 1-(x-Q(1,2))*(x-Q(1,2))
w2 = 1-x*x
Y = (y2/w2).power(Q(1,2),p)
V = (y2*w2).power(Q(1,2),R/4)
assert (Y*Y*w2-y2).c == (V*V-y2*w2).c == (K(),)*(N+1)
D = 2*x*(1+Y)
a2 = 1+2*x
b2 = Q(1,4)+y2+w2+2*V
c2 = 4*x*x
assert a2[0] == b2[0] == c2[0] == p*p
P = c2-p*b2+a2/p
print('P', P.c)

def F(A, s=s0):
    def norm(z):
        return 1-s/A*((z/(p*p)).power(Q(-A,2),1)-1)
    a,b,c = (norm(z) for z in (a2,b2,c2))
    return 1+D-((1+D)*(1+D)/(2*D))*(a/b)-2*c/a


assert P[0] == 0 and P[1] == 5+5*R and P[2] == 10+2*R
q = 4-2*R/5
C3 = [-116+142*R/5,-78+26*R,-10+4*R]
C4 = [(-2617+2281*R)/60,(-3285+1741*R)/60,(-187+91*R)/12,(-15+7*R)/12]
assert all(c.sign() == -1 for c in C3)
assert all(c.sign() == 1 for c in C4)

def polynomial(coeff, x):
    return sum(c*x**i for i,c in enumerate(coeff))

# F_n has degree at most n-1 in A, at most n in s (n >= 1).
# These grids therefore establish the polynomial identities for all A,s.
for A in range(3,7):
    f = F(A)
    assert f[0] == 0
    assert f[3] == polynomial(C3,A-3)
    assert f[4]-f[3]*(q+2*P[2]/P[1]) == polynomial(C4,A-3)
    for h in [-1,0,1]:
        g = F(A,s0+h)
        assert g[1] == 5*(1-R)*h
        assert g[2] == q*g[1] + (-15+5*R)*h*h

print('F3 ascending in A-3:', C3)
print('corrected F4 ascending in A-3:', C4)

def log_bounds(r):
    t = (r-1)/(r+1)
    assert 0 < t < 1
    n = 52
    s = 2*sum(t**(2*i+1)/(2*i+1) for i in range(n))
    return s, s+2*t**(2*n+1)/((2*n+1)*(1-t*t))

d = 10**22
lo = Q(isqrt(5*d*d),d)
hi = lo + Q(1,d)
left = Q('3.120368562858')
right = Q('3.120368562859')
assert left*log_bounds((1+hi)/2)[1] < log_bounds(1+left*lo/2)[0]
assert right*log_bounds((1+lo)/2)[0] > log_bounds(1+right*hi/2)[1]
print('3.120368562858 < Ac < 3.120368562859')
print('All exact tests passed.')
