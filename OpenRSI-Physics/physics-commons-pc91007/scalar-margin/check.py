"""Best margin in the relaxed scalar inequality. Python-flint 0.9.0.
SPDX-License-Identifier: Apache-2.0
"""
from flint import arb, arb_series, ctx
from box import Q, K0, K1, cover, Counter
ctx.prec=200
ctx.cap=3
k=2*arb.pi()/3
def ri(t):
    return arb(t.numerator)/t.denominator
def ball(l,h):
    return ri((l+h)/2)+arb(0,ri((h-l)/2))
def test(l,h):
    r=arb_series([ball(l,h),1],prec=3)
    m=1-r
    R=(1+2*r)**3/6-16*m**3/27
    D=4-32*m**2/27
    v=(3*r-R)/D
    a=1-4*r*k
    b=1-32*r*k*m**2/27
    t=(v+(v*v+4*v).sqrt())/2
    s=1/(2+t)
    L=3*k+a*v/(r*r)
    u=ball(Q(39,100),Q(42,100))
    deriv=R*k/r+b*(1/(1-u)**2-4)/(r*r)+25*(1-2*u)/4
    assert a[0]<0 and b[0]>0 and deriv[0]<0 and L[0]>0
    assert D[0]>0 and v[0]>0 and 39<100*s[0]<42
    assert (s*v-r*r)[0]>0 and (9*s/2-4*(1+2*r)/9)[0]>0
    return s*L-arb(49)/16+25*s*(1-s)/4,s

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    assert ri(K0)<k<ri(K1)
    margin=1-4*K1/10
    assert 3*K0*Q(3,10)+margin>Q(49,16)-Q(25,4)*Q(21,100)+Q(57,1000)
    assert margin*Q(16,100)/Q(7,10)>(Q(49,16)+Q(57,1000))/100
    counts=Counter()
    cover(Q(1,10),Q(1),Q(0),Q(1,2),0,counts)
    print("Leaf counts (-1 denotes the inner region)",sorted(counts.items()))
    l,h=Q(19,100),Q(23,100)
    n=240
    for i in range(n):
        f,_=test(l+i*(h-l)/n,l+(i+1)*(h-l)/n)
        assert f[2]>0
    assert test(l,l)[0][1]<0<test(h,h)[0][1]
    for i in range(88):
        t=(l+h)/2
        v=test(t,t)[0][1]
        if v<0:l=t
        else:
            assert v>0
            h=t
    f,s=test(l,h)
    assert 5666<10**5*f[0]<5700
    for name,x in [('r',ball(l,h)),('s',s[0]),('margin',f[0])]:
        u=(x*10**19).floor().unique_fmpz()
        assert u is not None and u<x*10**19<u+1
        print(name,'in (b,b+10^-19), b = 0.'+str(u).zfill(19))
