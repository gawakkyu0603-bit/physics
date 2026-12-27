"""PC-91073. Integer interval and rational verification. Python 3.11 or later."""
from fractions import Fraction as Q
from math import comb, factorial

S = 10**14
class I:
    __slots__ = ("l", "h")
    def __init__(self, lo, hi):
        self.l, self.h = lo, hi
    def __add__(a, b):
        if isinstance(b, int): return I(a.l + S*b, a.h + S*b)
        return I(a.l+b.l, a.h+b.h)
    __radd__ = __add__
    def __neg__(a): return I(-a.h, -a.l)
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return -a+b
    def __mul__(a,b):
        if isinstance(b,int):
            return I(a.l*b,a.h*b) if b>=0 else I(a.h*b,a.l*b)
        p=(a.l*b.l,a.h*b.l,a.l*b.h,a.h*b.h)
        return I(min(p)//S,-(-max(p)//S))
    __rmul__ = __mul__
    def __truediv__(a,b):
        if isinstance(b,int):
            assert b>0
            return I(a.l//b,-(-a.h//b))
        return a*b.recip()
    def recip(a):
        assert a.l>0
        return I(S*S//a.h,-(-S*S//a.l))
    def __rtruediv__(a,b): return a.recip()*b
    def half(a):
        t=(a.l+a.h)//2
        return [I(a.l,t),I(t,a.h)]

def iv(i,j=None,d=1000):
    if j is None: j=i
    return I(S*i//d,-(-S*j//d))
def mn(a,b): return I(min(a.l,b.l),min(a.h,b.h))
def exp_low(x):
    # positive interval argument
    assert x.l>=0
    y=iv(1000)
    for j in range(16,0,-1): y=1+x*y/j
    return y

k=iv(1050)
u=iv(1240)
alphas=[iv(i) for i in (600,450,350,380,400,360,420,500,550,650,700,750,800,850,900,950,975,325,300,375,390,410,430,470,480)]
zero=iv(0)

def box(m,s,c,e):
    q=1-m
    v=q*(1+m)
    ev=e/v if e.h else zero
    b=(1+ev*m)/(1-(2+c)*v)
    # b in the code is b/v in the paper
    R=s+2*m*b+2*ev
    if R.h<=0 or ((1+m)*s).l>S: return True
    x=m+v*s
    t=v*s/m
    lam=mn(m,2*m-u*x)
    if (b*lam-ev).l<=0: return False
    D=2+I(0 if R.l<0 else R.l,R.h)/(b*lam-ev)
    T=q+2/(exp_low(2*D)-1)
    B=1+(2+c)*v*b-v*b*s*(1+k*t)/m
    if (B-e*s).l<=0 or B.l<=0: return False
    if t.l<iv(-1200).l or (1-t-k*t*t).l<=0: return False
    if e.h and (b*v).h>iv(312).h: return False
    loss=v*b/m*((1-c*v)*(1+k*t)+2*k*v)
    for a in alphas:
        r=a*s
        A=1-2*m*r-v*r*r
        if A.l<=0: continue
        if (B*(m+v*r)-e*(1-m*r)).l<=0: continue
        if (B-2*e*r-e*T*r*r-(B*T+e)*D*A).l<=0: continue
        P=((1+m)*(1+m)/(1-2*(1+m)*r/3)-q*q/(1+mn(q*r,zero)))/4
        if ((B-e*s)*a*a*P+(B-e*r)*(1-a)*a*(2*m+v*r)/A-e*a*(2-a)-loss).l>0:
            return True
    return False

def prove(e):
    seen=0
    m=iv(905,975) if e.h else iv(861,1000)
    c=iv(0,1,55)
    s=iv(-5000,540)
    v=1-m*m
    ev=e/v if e.h else zero
    if e.h: assert ((v+e*m)/(1-(2+c)*v)).h<iv(312).l
    assert ((2*m*(1+ev*m)/(1-(2+c)*v))+2*ev).h<5*S
    assert ((1+m)*iv(540)).l>S
    todo=[(m,s,c,0)]
    while todo:
        m,s,c,depth=todo.pop()
        if box(m,s,c,e):
            seen+=1
            continue
        assert depth<38,(m.l,s.l,c.l)
        i=max(range(3), key=lambda i:[30*(m.h-m.l),s.h-s.l,3*(c.h-c.l)][i])
        for h in (m,s,c)[i].half():
            a=[m,s,c,depth+1]
            a[i]=h
            todo.append(a)
    print("scalar certificate, 1000 epsilon =", e.l*1000//S, "terminal boxes =",seen)

def ex(t):
    # Taylor through term 46 at a nonnegative input at most one.
    assert 0<=t.l<=t.h<=S
    x=iv(1000)
    for j in range(46,0,-1): x=1+t*x/j
    return x+I(0,1+2*S//factorial(47))

def exp256(t):
    x=ex(t/256)
    for _ in range(8): x=x*x
    return x

def scalars():
    def E(t): return exp256(t)
    def ch(t):
        x=E(t)
        return (x+1/x)/2
    def th(t):
        x=E(2*t)
        return (x-1)/(x+1)
    def g_gt(x,y): return (ch(x)-E(y+x*x/4)).l>0
    assert g_gt(iv(3000),zero)
    assert g_gt(iv(1300),iv(255))
    assert (ch(iv(600))-E(iv(100)+iv(600)*iv(600)/4)).h<0
    for j in (600,1300):
        t=iv(j)
        assert (th(t)-t/2).l>iv(200).h
    assert th(iv(1300)).l>iv(861).h
    assert th(iv(1500)).l>iv(905).h and th(iv(2160)).h<iv(975).l
    assert E(iv(1300)*iv(1300)/4).h<iv(1600).l
    assert E(iv(1680)*iv(1680)/4).l>2*S
    for j in (1680,2160):
        t=iv(j)
        assert (ch(t)-ch(iv(1300))*E(iv(57)+(t*t-iv(1300)*iv(1300))/4)).l>0
    assert E(iv(57)*111).l>500*S
    assert (iv(4200)*iv(1600)*(iv(600)/E(iv(155)*111)+1/(iv(200)*111))).h<iv(310).l
    assert (iv(14)*3*2*500*iv(480)*iv(480)*iv(480)/12).l>iv(380).h
    print("Gaussian comparison constants passed")

def finite():
    # Recalculation of Zhang and Cui, sections 2 and 2a.
    for n in range(2,111):
        levels=range(n//2+1)
        X=[(n-2*k)**2 for k in levels]
        D=[iv(4*k*(n-k),d=n-1) for k in levels]
        p=[comb(n,k)/exp256(D[k])/(2 if 2*k==n else 1) for k in levels]
        F=sum(x*w for x,w in zip(X,p))/sum(p)
        A=[w*(x-F) for x,w in zip(X,p)]
        K=[k for k in levels if (X[k]-F).l>0]
        if n<=47:
            assert K==[0]
            assert (X[1]-F).h<0
            continue
        assert K in ([0,1],[0,1,2])
        assert (X[K[-1]+1]-F).h<0
        ratio=zero
        for k in K[1:]:
            B=zero
            q=n-k
            for l in range(K[-1]+1,(n+1)//2):
                b=n-l
                alpha=iv(b*(b-1),d=q*(q-1))
                beta=iv(b*(l-k),d=q*(q-1))
                gamma=iv(b*(n-2*l),d=(n-1)*(n-2))
                lam=alpha/(1+beta*k/gamma)
                def excess(t): return exp256(t)-1-t
                B=B-A[l]*excess(lam*D[k])/excess(D[k])
            assert B.l>0
            ratio=ratio+A[k]/B
        assert ratio.h<S
    print("Zhang-Cui layer criteria independently recalculated: 2 through 110")

if __name__=="__main__":
    prove(zero)
    prove(iv(14))
    S=10**72
    zero=iv(0)
    scalars()
    finite()
