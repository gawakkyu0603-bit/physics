"""Uniform reflection certificate for inverse exponents 2 through 61/20.

Run with CPython and python-flint 0.9.0. See band.md for the identities.
Each exclusion uses a strict interval comparison. Unresolved cells at the
specified depth raise an exception. No numerical root data is used.
"""
from flint import arb as A,ctx
from itertools import combinations
from collections import Counter
ctx.prec=80
zero=A(0)
one=A(1)
three=list(combinations(range(5),3))
four=list(combinations(range(5),4))
p=A.pi()

def away(v):
    return v>0 or v<0

def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]

def sq(v):
    return v[0]*v[0]+v[1]*v[1]

def diff(a,b):
    return a[0]-b[0],a[1]-b[1]

def sgn_reject(s):
    return any(c>0 for c in s) and any(c<0 for c in s)

def det3(v,w,z):
    return (v[0]*(w[1]*z[2]-w[2]*z[1])+v[1]*(w[2]*z[0]-w[0]*z[2])
            +v[2]*(w[0]*z[1]-w[1]*z[0]))

def residuals(l,b,P):
    M={(i,j,k):det3(l[i],l[j],l[k])*b[i]*b[j]*b[k] for i,j,k in three}
    for i,j,k,t in four:
        yield (M[i,j,k]*P[t]-M[i,j,t]*P[k]+M[i,k,t]*P[j]-M[j,k,t]*P[i])

class AD:
    """Enclosures on the whole cell, at its center, and for both partials."""
    __slots__=('u','v','dr','dt')
    def __init__(self,u,v,dr,dt):
        self.u,self.v,self.dr,self.dt=u,v,dr,dt
    def __neg__(a):
        return AD(-a.u,-a.v,-a.dr,-a.dt)
    def __add__(a,b):
        if type(b) is AD: return AD(a.u+b.u,a.v+b.v,a.dr+b.dr,a.dt+b.dt)
        return AD(a.u+b,a.v+b,a.dr,a.dt)
    __radd__=__add__
    def __sub__(a,b):
        if type(b) is AD:return AD(a.u-b.u,a.v-b.v,a.dr-b.dr,a.dt-b.dt)
        return AD(a.u-b,a.v-b,a.dr,a.dt)
    def __rsub__(a,b):
        return AD(b-a.u,b-a.v,-a.dr,-a.dt)
    def __mul__(a,b):
        if type(b) is AD:
            return AD(a.u*b.u,a.v*b.v,a.dr*b.u+b.dr*a.u,a.dt*b.u+b.dt*a.u)
        return AD(a.u*b,a.v*b,a.dr*b,a.dt*b)
    __rmul__=__mul__
    def inv(a):
        if not away(a.u): raise ZeroDivisionError
        d=(-1/a.u)/a.u
        return AD(1/a.u,1/a.v,a.dr*d,a.dt*d)
    def __truediv__(a,b):
        if type(b) is AD:return a*b.inv()
        return AD(a.u/b,a.v/b,a.dr/b,a.dt/b)
    def __rtruediv__(a,b):
        return a.inv()*b
    def sqrt(a):
        if not (a.u>0): raise ZeroDivisionError
        u=a.u.sqrt()
        d=1/(2*u)
        return AD(u,a.v.sqrt(),d*a.dr,d*a.dt)
    def sin_cos(a):
        s,c=a.u.sin_cos()
        u,v=a.v.sin_cos()
        return AD(s,u,c*a.dr,c*a.dt),AD(c,v,-s*a.dr,-s*a.dt)


def powpos(a,k):
    if a>0:return (a.log()*k).exp()
    return A(0,(a.abs_upper().log()*k).exp().abs_upper()) if not a.is_zero() else zero

def scale(a,k):
    # (a^(-k) - 1)/(1-a^2) is decreasing in a and increasing in k
    def endpoint(x,u):
        if x==1:return u/2
        return (-u*x.log()).expm1()/(1-x*x)
    return endpoint(a.upper(),k.lower()).union(endpoint(a.lower(),k.upper()))


K=A(101,21)/40   # Exponent range [2, 61/20].
M=A(101)/40      # Center.
W=A(21)/20       # Width.
N=8              # Remainder order.

def expseq(a):
    if not a.u>0:raise ZeroDivisionError
    # Coefficients of a^(-k) through N-1 at M, then order N on K.
    z=AD(-a.u.log(),-a.v.log(),-a.dr/a.u,-a.dt/a.u)
    def ez(K):
        u=(K*z.u).exp()
        return AD(u,(K*z.v).exp(),u*K*z.dr,u*K*z.dt)
    v=ez(M)
    w=ez(K)
    for n in range(N):
        yield v
        v=v*z/(n+1)
    for n in range(1,N+1):w=w*z/n
    yield w

def series(R,x,y,a,sign):
    r=R
    rr=r*r
    h=(1-rr/4).sqrt()
    f=sign*(1/(a*a)-one/4).sqrt()
    X=(x-r)/2-y*f
    Y=y/2+(x-r)*f
    bb=1+rr+2*r*X
    cc=2-r*x-2*h*y
    ee=2+r*X-2*h*Y
    H=x-r/2
    G=X+r/2
    D1=h*(x-r)+r*y/2
    D3=-h*(X+r)+r*Y/2
    D2=H*(h-Y)-G*(h-y)
    L=[r,a,cc.sqrt(),ee.sqrt(),bb.sqrt()]
    pairs=[(1,4),(0,2),(1,3),(2,4),(3,0)]
    seqs=[expseq(z) for z in L+[L[i]*L[j] for i,j in pairs]]
    # Equations (4) are linear in the five neighboring d-products.
    A0=1/(r*D2)
    B1=1/(D3*y)
    C4=1/(D1*Y)
    U1=(r-x)/y
    U4=(X+r)/Y
    V2=1/(r*Y)
    V3=1/(r*y)
    W=h/r
    for n,z in enumerate(zip(*seqs)):
        q=[z[5+i]-z[b]-z[c]+(1 if n==0 else 0) for i,(b,c) in enumerate(pairs)]
        A=A0*q[0]
        B=B1*q[1]+A*U1
        C=C4*q[4]+A*U4
        T=(B+C)*W-A
        U=(B-C)/2
        yield V2*q[2]-T*H-U*(h-y),V3*q[3]+T*G-U*(Y-h)

def horner(c,h):
    z=c[-1]
    for v in c[-2::-1]:z=v+z*h
    return z

def try_series(r,t,sign,a1,y):
    try:
        R=AD(r,r.mid(),one,zero)
        T=AD(t,t.mid(),zero,one)
        Y,X=(T*p).sin_cos()
        b=(1+R*R-2*R*X).sqrt()
        # Mean-value bound for each coefficient, including the remainder.
        pol=list(series(R,X,Y,b,sign))
        dr,dt=A(0,r.rad()),A(0,t.rad())
        c=[[row[i].v+row[i].dr*dr+row[i].dt*dt for row in pol] for i in (0,1)]
    except ZeroDivisionError:return False
    d=None
    def transverse():
        if sign!=1 or not away(y):return []
        # The segment from (r,a1) to (a1,r) lies in w x w.
        # The slot dr now stores the derivative along (1,-1).
        w=r.union(a1)
        try:
            R=AD(w,w.mid(),one,zero)
            a=AD(w,w.mid(),-one,zero)
            x=(1+R*R-a*a)/(2*R)
            b=(1-x*x).sqrt()
            pol=list(series(R,x,b if y>0 else -b,a,sign))
            return [[row[i].dr for row in pol] for i in (0,1)]
        except ZeroDivisionError:return []
    # Bisect only the exponent. A failed subcell triggers shape subdivision.
    stack=[(0,0)]
    while stack:
        i,j=stack.pop()
        H=(A(2*i+1,1)/(2<<j)-one/2)*W
        if any(away(horner(v,H)) for v in c):continue
        if j>=2:
            if d is None:d=transverse()
            if any(away(horner(v,H)) for v in d):continue
        if j>=8:return False
        stack.extend((2*i+b,j+1) for b in (0,1))
    return True


def test(r,t,sign):
    y,x=(t*p).sin_cos()
    rr=r*r
    aa=one+rr-2*r*x
    if aa<rr or aa<one/4 or aa>A(1521)/400: return 'r1'
    if not (aa>0 and aa<4 and rr<4): return 'maybe'
    h=(1-rr/4).sqrt()
    f=sign*((1-aa/4)/aa).sqrt()
    X=(x-r)/2-y*f
    Y=y/2+(x-r)*f
    bb=one+rr+2*r*X
    if bb<rr or bb<one/4: return 'r4'
    cc=2-r*x-2*h*y
    ee=2+r*X-2*h*Y
    if cc<rr or ee<rr or cc<ee or cc<one/4: return 'r23'
    # aa, bb, cc, ee enclose a_1^2, a_4^2, a_2^2, a_3^2.
    P1=(r/2,zero)
    P2=(x-r/2,y)
    P3=(zero,h)
    P4=(X+r/2,Y)
    E1=(x-r,y)
    E2=diff(P3,P2)
    E4=(-r-X,-Y)
    D1=cross(E1,E2)
    tc=1-cc
    te=1-ee
    t1=2*x-r
    t4=-2*X-r
    t0=1-r
    if sgn_reject([t0*t1*y,t1*tc*D1,t4*t0*Y]): return 'sign1'
    if not (bb>0 and cc>0): return 'maybe'
    # Here E3 is E_3 / tau. D2 and D3 use this rescaled vector.
    if ee<one/2:
        S=(X-r/2,Y+h)
        if not (sq(S)>0): return 'maybe'
        n=sq(S).sqrt()
        E3=(-S[1]/n,S[0]/n)
        tau=(-r*Y-2*h*X)/n
        a3=abs(tau)
    elif ee>0:
        E3=diff(P4,P3)
        a3=ee.sqrt()
        tau=one
    else: return 'maybe'
    D2=cross(E2,E3)
    D3=cross(E3,E4)
    if sgn_reject([t0*t1*y,t1*tc*D1,tc*te*D2*tau,te*t4*D3*tau,t4*t0*Y]): return 'sign'
    a1=aa.sqrt()
    a4=bb.sqrt()
    a2=cc.sqrt()
    l=[(zero,one,zero)]+[(cross(P,E),*E) for P,E in zip((P1,P2,P3,P4),(E1,E2,E3,E4))]
    b=(D2,D3,Y,y,D1)
    def branch(k):
        # d1 and d4 below are delta_1 and delta_4 of the proof.
        d1=t1*scale(a1,k)
        d4=t4*scale(a4,k)
        d2=tc*scale(a2,k)
        R=powpos(r,k)
        c0=one-R
        c3=one-powpos(a3,k)
        if ee<one/2:
            mag=powpos(a3,k-1)
            fac=tau/abs(tau)*mag if away(tau) else A(0,mag.abs_upper())
        else:
            fac=powpos(a3,k)
        w=(R*r*fac*d4*d1,c0*fac*d2,R*d1*c3,R*fac*d2*d4,c3*c0)
        for f in residuals(l,b,w):
            if away(f):return 'det'
        return 'maybe'
    if branch(K)!='maybe':return 'det'
    if t.rad()<one/128 and try_series(r,t,sign,a1,y): return 'jet'
    if t.rad()<one/256 and all(branch(2+W*A(2*i+1,1)/16)!='maybe' for i in range(8)): return 'multi'
    return 'maybe'

def explore():
    count=Counter()
    last=0
    for s in (-1,1):
        stack=[(0,0,0)]
        while stack:
            i,j,d=stack.pop()
            r=A(13*(2*i+1),13)/(16<<d)
            t=A(2*j+1,1)/(1<<d)-1
            k=test(r,t,s)
            count[k]+=1
            last=max(last,d)
            if k!='maybe':continue
            if d>=25:raise ArithmeticError("unresolved box",s,d,i,j)
            stack.extend((2*i+a,2*j+b,d+1) for a in (0,1) for b in (0,1))
    total=sum(count.values())
    if total!=2+4*count["maybe"]:raise ArithmeticError("coverage")
    print("Inverse exponent interval [2, 61/20]")
    print("Cells",total,"subdivisions",count["maybe"],"max depth",last)
    print("Leaves",sorted((k,n) for k,n in count.items() if k!="maybe"))
    print("PASS")

if __name__=='__main__':
    explore()
