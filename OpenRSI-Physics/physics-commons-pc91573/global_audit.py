"""Independent interval audit of the A4 count on [2,64]. Requires python-flint 0.9.0."""
from flint import arb as A, arb_series as Series, ctx
from collections import Counter
from fractions import Fraction as F

ctx.prec=123
ctx.cap=4


def need(q):
    if not q:
        raise ArithmeticError


def ball(a,b):
    x,y=A(a.numerator)/a.denominator,A(b.numerator)/b.denominator
    z=x.union(y)
    need(z.contains(x) and z.contains(y))
    return z


def away(x):
    return x>0 or x<0


def evaluate(p,K,right=False):
    # p is x on the main region and w in the boundary layer.
    t=Series([p,1])
    if right:
        w,x=t,(1-t*t).sqrt()
    else:
        x,w=t,(1-t*t).sqrt()
    y=(1-(x-A(1)/2)*(x-A(1)/2)).sqrt()
    X=2*x*(y+w)
    a=1-((1+2*x).log()*(-K/2)).exp()
    b=1-((A(1)/4+(y+w)*(y+w)).log()*(-K/2)).exp()
    c=1-((2*x).log()*(-K)).exp()
    # Clear denominators on the right so w=0 is admissible.
    if right:
        v=w/X
        return 2*(1+v)*a*b-(1+v)*(1+v)*a*a-4*v*b*c
    if not (a[0]>0 and b[0]>0):
        return None
    D=X/w
    return 1+D-(D+2+1/D)*a/(2*b)-2*c/a


def verify(mode,xl,xh,kl,kh):
    stack=[(xl,xh,kl,kh,0)]
    count=Counter()
    right=(mode=="right")
    while stack:
        l,h,k,m,d=stack.pop()
        need(d<56)
        x,K=ball(l,h),ball(k,m)
        f=evaluate(x,K,right)
        if f is not None:
            if mode=="third":
                if f[3]<0:
                    count["third"]+=1
                    continue
            elif mode=="isolated":
                if away(f[1]):
                    count["isolated"]+=1
                    continue
            elif away(f[0]) or (f[1]>0 if right else f[1]<0):
                count["value or derivative"]+=1
                continue
            else:
                c=evaluate(x.mid(),K,right)
                if c is not None and away(c[0]+f[1]*A(0,x.rad())):
                    count["midpoint"]+=1
                    continue
        if (h-l)*24>m-k:
            c=(l+h)/2
            stack.extend([(l,c,k,m,d+1),(c,h,k,m,d+1)])
        else:
            c=(m+k)/2
            stack.extend([(l,h,k,c,d+1),(l,h,c,m,d+1)])
    print(mode,xl,xh,kl,kh,dict(count))


if __name__=="__main__":
    l,r=F(49,64),F(55,64)
    verify("third",l,r,F(3),F(7,2))
    verify("isolated",l,r,F(2),F(3))
    verify("isolated",l,r,F(7,2),F(64))
    verify("left",F(1,2),l,F(2),F(64))
    verify("left",r,F(61,64),F(2),F(64))
    verify("right",F(0),F(5,16),F(2),F(64))
    need(F(61,64)**2+F(5,16)**2>1)
    print("PASS")

