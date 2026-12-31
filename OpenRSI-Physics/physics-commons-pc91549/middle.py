"""Validated local expansions on compact rectangles of the rate-time plane."""
from flint import arb as A, arb_poly as P, ctx
from math import factorial
from time import perf_counter
from functools import lru_cache
import sys
sys.tracebacklimit=2
ctx.prec=460
one=A(1)
pi=A.pi()
fac=[factorial(i) for i in range(140)]
inv=[one/f for f in fac]

def term(m,t,c,n):
    z=A(m*m)/(4*t)
    v=z.sqrt()
    h=c.sqrt()
    a=(-2*v*h).exp()*(v-h).erfc()
    b=(2*v*h).exp()*(v+h).erfc()
    g0=v/pi.sqrt()*(-z-c).exp()
    U=[(a+b)/2,v*(a-b)/(2*h)]
    for d in range(1,n+m):
        U.append((z*U[-2]+(d-.5)*U[-1]-g0)/c)
    # C_j=integral of (1-u)^j/j! with the centered density
    C=(P([v*(-1)**j*inv[j] for j,v in enumerate(U)])*P(inv[:n+m+1])).coeffs()
    C=[v*fac[j] for j,v in enumerate(C)]
    # g(x)=g0 exp(-c x+z*x/(1+x)) (1+x)^(-3/2)
    G=[g0]
    for d in range(n):
        v=(z-c-1.5-2*d)*G[d]
        if d>=1: v-=(2*c+0.5+d)*G[d-1]
        if d>=2: v-=c*G[d-2]
        G.append(v/(d+1))
    H={}
    for j in range(m+1):
        H[j]=P([C[j+b]*inv[b]*inv[j] for b in range(n+1)])
    for k in range(n):
        H[-k-1]=P([G[k-b]*inv[b]*(-1)**b*fac[k] for b in range(k+1)])
    f=P([c,1])
    out=[P([]) for _ in range(n+1)]
    for j in (m-1,m):
        p=((-1)**(m-1))*f**j
        for i in range(n+1):
            out[i]+=((H[j-i]*p).truncate(n+1))*inv[i]
    return out

def bounds(t,c,R,B):
    a=A(19)/(80*t*(1+R))
    b=(c+B)*(1-R)
    W=(c+B)*(1+R)
    W2=(20*(1+R)/(1-R)).sqrt()*B.exp()
    u=one
    for m in range(1,65):
        z=a*m*m
        d=z+b if z>b else 2*(z*b).sqrt()
        u2=u*W/m
        yield W2*(-d).exp()*(u+u2)
        u=u2

def dtail(n,r):
    # second rising factorial at index n+1 majorizes falling derivatives of order <=2
    return (n+2)*(n+3)*r**(n-1)/(1-r)**3
def prepare(t,c,n,dx,db,R,B,target):
    # Cauchy majorant on the polydisc
    R=A(R)
    B=A(B)
    total=0
    out=[P([]) for _ in range(n+1)]
    for m,u in enumerate(bounds(t,c,R,B),1):
        if m>1 and u<target and (c+B)*(1+R)*2*(-2*(A(19)*(c+B)*(1-R)/(80*t*(1+R))).sqrt()).exp()<m:
            break
        total+=u
        out=[x+y for x,y in zip(out,term(m,t,c,n))]
    else:
        raise ArithmeticError("increase term bound")
    rx=dx/R
    rb=db/B
    # tail over omitted CDF terms, then over omitted Taylor coefficients
    delta=(2*u*4/(1-rx)**3/(1-rb)**3 +
       total*(dtail(n,rx)*2/(1-rb)**3+dtail(n,rb)*2/(1-rx)**3))
    errors=[A(0,(delta*e).upper()) for e in ((1+1/B),1/R,(1+1/B)**2,(1+1/B)/R,1/(R*R))]
    h=out+[P([]),P([])]
    data=[]
    for i,f in enumerate(out):
        g=h[i+1]*(i+1)
        j=f.derivative()-f
        data.append((j,g,j.derivative()-j,g.derivative()-g,h[i+2]*((i+1)*(i+2))))
    return data,errors,m-1

def pos(p,x1,x2,depth=0):
    if p(A(x1).union(A(x2)))>0:
        return True
    z=(x1+x2)/2
    if depth>7 or not p(A(z))>0:
        return False
    return pos(p,x1,z,depth+1) and pos(p,z,x2,depth+1)

def check(data,errors,x1,x2,b1,b2,depth=0):
    b=A(b1).union(A(b2))
    a,d,f,g,h=[P([w(b) for w in v])+e for v,e in zip(zip(*data),errors)]
    if pos(-f*d*d+2*a*g*d-h*a*a,x1,x2):
        return 1
    if depth>=10:
        raise ValueError("subdivision")
    z=(b1+b2)/2
    return check(data,errors,x1,x2,b1,z,depth+1)+check(data,errors,x1,x2,z,b2,depth+1)

if __name__=="__main__":
    print("This module supplies the Taylor bounds. Run python sweep.py to check the compact region.")

