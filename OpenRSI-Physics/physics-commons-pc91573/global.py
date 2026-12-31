"""Exact finite certificate for the A4 root count on [2,64]. Standard Python only."""
from math import isqrt
from collections import Counter

if not __debug__:
    raise RuntimeError("This proof check requires assertions enabled.")

B = 1 << 80

class I:
    __slots__ = ("l","h")

    def __init__(self,l,h=None):
        self.l = l
        self.h = l if h is None else h
        assert isinstance(l,int) and isinstance(self.h,int) and l<=self.h

    def __repr__(self):
        return f"[{self.l/B:.8g}, {self.h/B:.8g}]"

    def __neg__(self):
        return I(-self.h,-self.l)

    def __add__(self,o):
        if isinstance(o,int):
            return I(self.l+B*o,self.h+B*o)
        return I(self.l+o.l,self.h+o.h)
    __radd__=__add__

    def __sub__(self,o):
        if isinstance(o,int):
            return I(self.l-B*o,self.h-B*o)
        return I(self.l-o.h,self.h-o.l)

    def __rsub__(self,o):
        return -self+o

    def __mul__(self,o):
        if isinstance(o,int):
            return I(self.l*o,self.h*o) if o>=0 else I(self.h*o,self.l*o)
        p=self.l*o.l,self.l*o.h,self.h*o.l,self.h*o.h
        return I(min(p)//B,-(-max(p)//B))
    __rmul__=__mul__

    def __truediv__(self,o):
        if isinstance(o,int):
            assert o>0
            return I(self.l//o,-(-self.h//o))
        return self*o.inv()

    def __rtruediv__(self,o):
        return self.inv()*o

    def inv(self):
        if self.l<=0:
            raise ZeroDivisionError
        return I(B*B//self.h,-(-B*B//self.l))

    def sqrt(self):
        if self.l<=0:
            raise ZeroDivisionError
        return I(isqrt(self.l*B),isqrt(self.h*B-1)+1)

    def negpow(self,a):
        # Use only for a true base >= 1.
        if self.h<B:
            raise ValueError
        return I(pow_bound(B*B//self.h,a.h,False),pow_bound(-(-B*B//max(B,self.l)),a.l,True))


def pow_bound(y,a,up):
    # One endpoint of (y/B)^(a/B), returned at scale B.
    assert 0<y<=B and 0<a
    unit = min(B,a & -a)
    a //= unit
    shift = (B//unit).bit_length()-1
    if shift:
        for _ in range(shift):
            y=isqrt(y*B-1)+1 if up else isqrt(y*B)
    r=B
    adj=B-1 if up else 0
    while a:
        if a&1:
            r=(r*y+adj)//B
        y=(y*y+adj)//B
        a >>= 1
    return r


ONE=I(B)
HALF=ONE/2
def data(t,A,right):
    if right:
        w=t
        x=(1-w*w).sqrt()
        X=-w/x
        W=ONE
    else:
        x=t
        w=(1-x*x).sqrt()
        W=-x/w
        X=ONE
    y=(1-(x-HALF)*(x-HALF)).sqrt()
    Y=-(x-HALF)*X/y
    z=y+w
    Z=Y+W
    a2=1+2*x
    b2=ONE/4+z*z
    a=1-a2.negpow(A/2)
    b=1-b2.negpow(A/2)
    d=1-(2*x).negpow(A)
    da=A*(1-a)*X/a2
    db=A*(1-b)*z*Z/b2
    dd=A*(1-d)*X/x
    if right:
        v=w/(2*x*z)
        V=(W-2*v*(X*z+x*Z))/(2*x*z)
        g=(1+v)*a
        G=V*a+(1+v)*da
        val=g*(2*b-g)-4*v*b*d
        der=2*G*(b-g)+2*g*db-4*(V*b*d+v*(db*d+b*dd))
    else:
        D=2*x*z/w
        H=(2*(z+x*Z)-D*W)/w
        C=(1+D)*(1+D)/(2*D)
        e=a/b
        r=d/a
        val=1+D-C*e-2*r
        der=H*(1-e*(1-1/(D*D))/2)-C*(da-e*db)/b-2*(dd-r*da)/a
    return val,der


def jet_mul(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(4)]

def jet_pow(a,r,init):
    y=[init]
    for i in range(1,4):
        y.append(sum(((r+1)*j-i)*a[j]*y[i-j] for j in range(1,i+1))/(i*a[0]))
    return y

def jet_div(a,b):
    return jet_mul(a,jet_pow(b,-1,1/b[0]))

def third(x,A):
    # Coefficient of h^3 in F(x+h,A).
    e=I(0)
    y2=[1-(x-HALF)*(x-HALF),1-2*x,-ONE,e]
    w2=[1-x*x,-2*x,-ONE,e]
    y=jet_pow(y2,HALF,y2[0].sqrt())
    w=jet_pow(w2,HALF,w2[0].sqrt())
    z=[u+v for u,v in zip(y,w)]
    b2=jet_mul(z,z)
    b2[0]+=ONE/4
    d0=[2*x,2*ONE,e,e]
    a2=[1+2*x,2*ONE,e,e]
    def factor(v,f):
        g=[-r for r in jet_pow(v,-f,v[0].negpow(f))]
        g[0]+=1
        return g
    a,b,d=factor(a2,A/2),factor(b2,A/2),factor(d0,A)
    D=jet_div(jet_mul(d0,z),w)
    P=D[:]
    P[0]+=1
    C=jet_div(jet_mul(P,P),D)
    return D[3]-jet_mul(C,jet_div(a,b))[3]/2-2*jet_div(d,a)[3]


def halves(a):
    m=(a.l+a.h)//2
    assert a.l<m<a.h
    return I(a.l,m),I(m,a.h)

def verify(t,A,kind,depth=0):
    counts[kind+'_boxes']+=1
    counts[kind+'_depth']=max(counts[kind+'_depth'],depth)
    if depth>52:
        raise ValueError(t,A,kind)
    try:
        if kind=='third':
            if third(t,A).h<0:
                return
        else:
            right=kind=='right'
            val,der=data(t,A,right)
            if kind=='isolated':
                if der.l>0 or der.h<0:
                    return
            else:
                if val.l>0 or val.h<0:
                    return
                if (der.l>0 if right else der.h<0):
                    return
                m=I((t.l+t.h)//2)
                if m.l==t.l or m.l==t.h:
                    raise ValueError
                c,_=data(m,A,right)
                v=c+(t-m)*der
                if v.l>0 or v.h<0:
                    return
    except ZeroDivisionError:
        pass
    if (t.h-t.l)*16>A.h-A.l:
        for sub in halves(t):
            verify(sub,A,kind,depth+1)
    else:
        for sub in halves(A):
            verify(t,sub,kind,depth+1)

if __name__=='__main__':
    counts=Counter()
    # Dyadic rational intervals. The two charts overlap.
    S=I(49*B//64,55*B//64)
    critical=I(3*B,7*B//2)
    full=I(2*B,64*B)
    verify(S,critical,'third')
    verify(S,I(full.l,critical.l),'isolated')
    verify(S,I(critical.h,full.h),'isolated')
    print('central strip',counts,flush=True)
    verify(I(B//2,S.l),full,'left')
    print('left',counts,flush=True)
    verify(I(S.h,61*B//64),full,'left')
    print('middle',counts,flush=True)
    verify(I(0,5*B//16),full,'right')
    print('complete',counts,flush=True)
