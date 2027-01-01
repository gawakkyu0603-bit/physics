"""Historical exploratory vortex test only. Run with python-flint 0.9.0 and arguments 24 2 0."""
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

def delr(a,t):
    return t*(1+a+a*a)/(a*a*a*(1+a))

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

phi=(one+(5*one).sqrt())/2
def ratio(a,k):
    # (1-a^(-k))/(1-phi^(-k)), monotone in k at fixed a.
    def at(z,q):
        return (-q*z.log()).expm1()/(-q*phi.log()).expm1()
    lo,hi=k.lower(),k.upper()
    b=a.lower()
    c=a.upper()
    return at(b,lo).union(at(b,hi)).union(at(c,lo)).union(at(c,hi))

def jet(a,k):
    if not (a.u>0):raise ZeroDivisionError
    d=k/(a.u*powpos(a.u,k)*(1-powpos(phi,-k)))
    return AD(ratio(a.u,k),ratio(a.v,k),a.dr*d,a.dt*d)

def equations(r,x,y,a1,sign,k):
    rr=r*r
    h=(1-rr/4).sqrt()
    f=sign*(1/(a1*a1)-one/4).sqrt()
    X=(x-r)/2-y*f
    Y=y/2+(x-r)*f
    bb=1+rr+2*r*X
    cc=2-r*x-2*h*y
    ee=2+r*X-2*h*Y
    d0=jet(r,k)
    d1=jet(a1,k)
    d2=jet(cc.sqrt(),k)
    d3=jet(ee.sqrt(),k)
    d4=jet(bb.sqrt(),k)
    H=x-r/2
    G=X+r/2
    D1=h*(x-r)+r*y/2
    D3=-h*(X+r)+r*Y/2
    D2=H*(h-Y)-G*(h-y)
    a=d1*d4/(r*D2)
    b=(d0*d2/D3-a*(x-r))/y
    c=(d0*d3/D1+a*(X+r))/Y
    T=(b+c)*h/r-a
    U=(b-c)/2
    return d1*d3/(r*Y)-T*H-U*(h-y), d2*d4/(r*y)+T*G-U*(Y-h)
def centered(r,t,sign,k):
    try:
        R=AD(r,r.mid(),one,zero)
        T=AD(t,t.mid(),zero,one)
        y,x=(T*p).sin_cos()
        a1=(1+R*R-2*R*x).sqrt()
        F=equations(R,x,y,a1,sign,k)
    except ZeroDivisionError:return False
    dr,dt=A(0,r.rad()),A(0,t.rad())
    return any(away(f.v+f.dr*dr+f.dt*dt) for f in F)

def transverse(r,a1,y,sign,k):
    if not away(y):return False
    w=r.union(a1)
    try:
        R=AD(w,w.mid(),one,zero)
        a=AD(w,w.mid(),-one,zero)
        x=(1+R*R-a*a)/(2*R)
        b=(1-x*x).sqrt()
        f,g=equations(R,x,b if y>0 else -b,a,sign,k)
        return away(f.dr) or away(g.dr)
    except ZeroDivisionError:return False
def test(r,t,sign,K):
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
        fac=tau*a3
    elif ee>0:
        E3=diff(P4,P3)
        a3=ee.sqrt()
        fac=a3*a3*a3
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
        d1=t1*scale(a1,k)
        d4=t4*scale(a4,k)
        d2=tc*scale(a2,k)
        R=powpos(r,k)
        c0=one-R
        c3=one-powpos(a3,k)
        fac=(tau/abs(tau)*powpos(a3,k-1) if away(tau) else A(0,powpos(a3,k-1).abs_upper())) if ee<one/2 else powpos(a3,k)
        w=(R*r*fac*d4*d1,c0*fac*d2,R*d1*c3,R*fac*d2*d4,c3*c0)
        for f in residuals(l,b,w):
            if away(f):return 'det'
        if r>1 and centered(r,t,sign,k):return 'ad'
        if sign==1 and transverse(r,a1,y,sign,k):return 'sym'
        return 'maybe'
    result=branch(K)
    return result

def explore(maxD,K):
    count=Counter()
    last=0
    rem=Counter()
    for s in [-1,1]:
        stack=[(0,0,0)]
        while stack:
            i,j,d=stack.pop()
            r=A(13*(2*i+1),13)/(16<<d)
            t=A(2*j+1,1)/(1<<d)-1
            k=test(r,t,s,K)
            count[k]+=1
            last=max(last,d)
            if k!='maybe': continue
            if d>=maxD:
                rem[(s,int(float(r.mid())*1000),int(float(t.mid())*1000))]+=1
                continue
            stack.extend((2*i+a,2*j+b,d+1) for a in (0,1) for b in (0,1))
    total=sum(count.values())
    if total!=2+4*count["maybe"]:print("unfinished",total)
    print("Cells",total,"subdivisions",count["maybe"],"max depth",last)
    print("Leaves",sorted((k,n) for k,n in count.items() if k!="maybe"))
    print("rem",len(rem),sum(rem.values()),rem.most_common(15))
if __name__=='__main__':
    from sys import argv
    explore(int(argv[1]),A(argv[2],argv[3]))
