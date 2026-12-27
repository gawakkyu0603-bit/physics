"""Independent finite checks for PC-91088. Run python -B check.py."""
from itertools import product
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

# A scale-S interval uses integer endpoints, each in units of 1/S.
S = 10**24
def upper(a, b):
    return -((-a)//b)

class I:
    def __init__(self, a, b=None):
        if b is None:
            self.l = self.h = a*S
        else:
            self.l, self.h = a, b
        assert self.l <= self.h
    def __neg__(self):
        return I(-self.h, -self.l)
    def __add__(self, v):
        v = interval(v)
        return I(self.l+v.l, self.h+v.h)
    __radd__ = __add__
    def __sub__(self, v):
        return self + (-v)
    def __rsub__(self, v):
        return (-self) + v
    def __mul__(self, v):
        v = interval(v)
        a = [x*y for x in (self.l,self.h) for y in (v.l,v.h)]
        return I(min(a)//S, upper(max(a), S))
    __rmul__ = __mul__
    def __truediv__(self, v):
        v = interval(v)
        if v.h < 0:
            return (-self)/(-v)
        assert v.l > 0
        return self*I(S*S//v.h, upper(S*S,v.l))
    def __rtruediv__(self, v):
        return interval(v)/self
    def root(self):
        assert self.l > 0
        return I(isqrt(S*self.l), isqrt(S*self.h)+1)

def interval(x):
    if isinstance(x,I):
        return x
    assert isinstance(x,int)
    return I(x)

def mat(A,B):
    a,b,c,d=A
    x,y,z,w=B
    return a*x+b*z,a*y+b*w,c*x+d*z,c*y+d*w

def det(A):
    return A[0]*A[3]-A[1]*A[2]

def inv(A):
    return scale(1/det(A),(A[3],-A[1],-A[2],A[0]))

def scale(z,A):
    return tuple(z*x for x in A)

def mul(A,x):
    return A[0]*x[0]+A[1]*x[1], A[2]*x[0]+A[3]*x[1]

def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))

def columns(x,y):
    return x[0],y[0],x[1],y[1]

turns = [0,4,2,7]
residual = [6,1,4,3]
entry = ['1','21','3','0']
cycle = ['30','01','21','13']
charge = (0,1,-1,0)
normal = [3,0,2,1,0,1,3,1]
allowed = [{j} for j in normal]
for i,a in zip(turns,entry):
    allowed[i].add(int(a[0]))

# Derive the common letters and mark each change.
triples = []
for s in range(4):
    old = turns[s]
    j = (s+1)%4
    first = int(entry[s][0])
    assert first not in allowed[residual[s]]
    triples.append(cycle[s]+str(first))
    target = [4,3,7,0][s]
    stale = old^1
    for step in range(6):
        common = allowed[target] & allowed[stale]
        assert common == {normal[target]}
        if step == len(entry[s])-1:
            assert target == turns[j] and stale == residual[j]
        assert str(normal[target]) == (entry[s][1:]+cycle[j]*3)[step]
        assert (normal[stale] == normal[target]) == (step%2==0)
        target ^= 1
        stale ^= 1
assert triples == ['301','012','213','130']
assert len(''.join(entry)) == 5
assert sum(charge[int(a)] for a in ''.join(entry)) == 1
assert [sum(charge[int(a)] for a in v) for v in cycle] == [0,1,0,1]
print("PASS change triples", *triples, "and entry charges")

def verify(d):
    r=d*(1+d)/(1-d)
    s=r.root()
    y=s.root()
    b=(1+d)*(1+d)/2
    assert (b-1).l>0 and (r-b*b).l>0
    g=(y/(1+d*d/r)).root()
    u=(1+d)*y/2
    t=y*g
    v=[(I(1),I(0)),(I(0),s),(u,u),(1/(2*u),-r/(2*u)),(t*d,t),
       (t/s,-t*d/s),(g,g*d),(g*d/r/s,-g*r/s)]
    B=[scale(1/s,(0,1,-1,0)),scale(b/(2*s),(1-r,1+1/r,-1-r,1-1/r)),
       scale(1/(2*b*s),(1-1/r,1+1/r,-1-r,1-r)),scale(1/s,(0,1/r,-r,0))]
    def act(word):
        A=(I(1),I(0),I(0),I(1))
        for c in word:
            A=mat(B[int(c)],A)
        return A
    polygon=[v[0],v[6],v[2],v[4],v[1],scale(-1,v[7]),scale(-1,v[3]),scale(-1,v[5])]
    polygon += [scale(-1,x) for x in polygon]
    forbidden=[mul(B[a],v[i]) for i in range(8) for a in range(4) if a not in allowed[i]]
    assert len(forbidden)==20
    for k,x in enumerate(polygon):
        y=polygon[(k+1)%16]
        for j,h in enumerate(polygon+forbidden):
            if j not in (k,(k+1)%16):
                assert det(columns(sub(y,x),sub(h,x))).l>S//1000
    bases=[]
    for i,j,c in zip(turns,residual,cycle):
        D=scale(-1,act(c))
        p=det(D)
        P=scale(1/(1-p),sub(D,(p,0,0,p)))
        U=columns(v[i],sub(v[j],mul(P,v[j])))
        assert det(U).l>0
        bases.append(U)
    for i in range(4):
        A=mat(inv(bases[(i+1)%4]),mat(act(entry[i]),bases[i]))
        T=scale(1/A[0],A)
        assert T[1].h<0 and T[2].l>0 and det(T).l>0
    return g

for k in range(64):
    verify(I((540*64+2*k)*S//64000,upper((540*64+2*k+2)*S,64000)))
print("PASS 64 contrast parameter boxes, strict facet and transfer signs")
for m in (1817622660329,1817622660330):
    r=I(m)/10**12
    d=(((1+r)*(1+r)+4*r).root()-1-r)/2
    g=verify(d)
    assert (g.h<S if m==1817622660329 else g.l>S)
print("PASS transition bracket")

# Independent diagnostic for (10). Trace numerator for products of
# [[1,r^-x],[-r^x,1]], with overall factor 2^(-length/2).
def diagnostic(w):
    e=abs(sum((-1)**i*x for i,x in enumerate(w)))
    if not e:
        return False
    cols=[]
    for k in range(2):
        top,bot=({0:1},{}) if k==0 else ({},{0:1})
        for x in w:
            a,b=top.copy(),bot.copy()
            for j,val in bot.items():
                a[j-x]=a.get(j-x,0)+val
            for j,val in top.items():
                b[j+x]=b.get(j+x,0)-val
            top,bot=a,b
        cols.append((top,bot)[k])
    tr={j:cols[0].get(j,0)+cols[1].get(j,0) for j in set(cols[0])|set(cols[1])}
    deg=max(j for j,v in tr.items() if v)
    assert 0<abs(tr[deg])<2**(len(w)//2)
    return True

count=sum(diagnostic(w) for n in range(2,15,2) for w in product((0,1),repeat=n))
print("PASS nonzero charge words through 14 slots",count)
print("Finite checks only. The proof treats unrestricted periods.")
