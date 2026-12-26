"""Arb verification of the intermediate range, endpoint tests and nine example bounds for PC-90993."""
from flint import arb as A, acb, ctx
ctx.prec=224

def profile(h):
    K=A.pi()/(2*A(1).agm(h.sqrt()))
    E=2*acb.elliptic_rg(0,h,1).real
    R=E/K
    return K,4*((2*(1+h)*R-h)/3-R*R),1+h-2*R

def verify(m100000,c1000,t10000):
    m=A(m100000)/100000
    K,Q,la=profile(1-m)
    cs=2-m+2*(1-m+m*m).sqrt()
    c=A(c1000)/1000
    chi=lambda z: K/(z.sqrt()*(K*z.sqrt()).tanh())
    A0=(A.pi()/K)**2
    T=Q/la
    r=A0/T
    W=la+c
    assert la>0 and Q>0 and c>cs and 0<r<1
    assert 2*c>Q*chi(W)
    C=Q*chi(W/3)*3/(8*W)*(A(3)/2+3*Q*chi(la)/c+Q*chi(W)/(4*c-2*Q*chi(W)))
    assert 0<C<1
    k,q2,mu=profile((-A(t10000)/10000).exp())
    assert q2*(k/K)**4>9*Q
    D=mu*(k/K)**2
    assert W>T*(1+(1-r).sqrt())+D and W*W*(1-C)>T*T*r
    assert c<cs*A(23)/20
    print("m =",str(m100000)+"/100000","c =",str(c1000)+"/1000","PASS")

from functools import lru_cache

@lru_cache(25000)
def point(u):
    h=(-A(u)/1000000).exp()
    K,Q,L=profile(h)
    return K,2*acb.elliptic_rg(0,h,1).real,Q,L,h

def strip(a,b):
    Ka,Ea,Qa,La,ha=point(a);Kb,Eb,Qb,Lb,hb=point(b)
    K=Ka.union(Kb)
    h=ha.union(hb)
    la=(La*Ka**2).union(Lb*Kb**2)/K**2
    Q=(Qa*Ka**4).union(Qb*Kb**4)/K**4
    if not(la>0 and Q>0):return False
    cs=1+h+2*(1-h+h*h).sqrt()
    c=cs*A(29)/25
    chi=lambda z: K/(z.sqrt()*(K*z.sqrt()).tanh())
    A0=(A.pi()/K)**2
    T=Q/la
    r=A0/T
    W=la+c
    if not (0<r.lower()<1 and 2*c>Q*chi(W)):return False
    C=Q*chi(W/3)*3/(8*W)*(A(3)/2+3*Q*chi(la)/c+Q*chi(W)/(4*c-2*Q*chi(W)))
    if not(0<C<1 and W*W*(1-C)>T*T*r):return False
    target=9*Qb*Kb**4
    lo,hi=0,640000000
    while hi-lo>1:
        mid=(lo+hi)//2
        k,_,q,_,_=point(mid)
        if k**4*q>target:hi=mid
        else:lo=mid
    k,_,q,mu,_=point(hi)
    if not(q*k**4>target):return False
    D=mu*(k/K)**2
    return W>T*(1+(1-r.lower()).sqrt())+D

def interval(a,b):
    if strip(a,b):return 1
    assert b-a>1,(a,b)
    mid=(a+b)//2
    return interval(a,mid)+interval(mid,b)

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Use enabled assertions")
    for row in [(10000,3859,3160),(25000,3675,8595),(50000,3468,20343),
                (75000,3403,38914),(90000,3427,61112),(95000,3441,76873),
                (99000,3443,111945),(99900,3430,160788),(99999,3412,257343)]:
        verify(*row)
    W=A(3)**(A(4)/3)
    c=W-1
    ch=A(8)/3
    C=ch*3/(8*W*(W/3).sqrt())*(A(3)/2+3*ch/c+(ch/W.sqrt())/(4*c-2*ch/W.sqrt()))
    assert C<1 and ch/W.sqrt()<2*c
    print("Long-rectangle auxiliary inequalities PASS")

    assert (-A(28)/100).exp()>A(3)/4 and (-A(12)).exp()<A(1)/100000
    assert point(280000000)[0]>130 and point(280000000)[4]<A(1)/10**30
    print("Uniform 29/25 ratio PASS. Cells", interval(280000,280000000))
