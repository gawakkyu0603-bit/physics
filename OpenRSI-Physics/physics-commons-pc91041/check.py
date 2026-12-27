# SPDX-License-Identifier: Apache-2.0
"""Rational certificates for PC-91041. Python 3 standard library."""
from fractions import Fraction as F
c = F(3,20)
k = F(27,100)
half = F(1,2)
D = 1 + 2*(half+c)**2
assert (F(1,8)-k*k)*(1-4*c*k) > F(3,40)*k*D
assert F(1,25) > F(3,40)*c*D
assert F(273,1000)**2 > F(2,27)
assert F(22,7)/12 < k and (F(22,7)/5)**2 < F(2,5)

def certify(a,bound,X,Y,case,depth=0):
    # u=x^2+y^2. Work with x alone and z=y^2 in Y.
    l,r=X
    p,q=Y
    lo,hi=sorted([l*l,r*r])
    assert l*r>=0
    if lo+p>bound:
        return (0,1,depth)
    q=min(q,bound-lo)
    h=c if case==0 else k
    Q=min((x+h)*(v+c) for x in X for v in X)+(1-4*c*h)*p
    # d = 1+2[(x+c)^2+(1-8c^2+16c^2 u)z].
    low=1+2*(max(l+c,-r-c,0)**2+(1-8*c*c+16*c*c*(lo+p))*p)
    u=min(hi+q,bound)
    high=1+2*(max(abs(l+c),abs(r+c))**2+(1-8*c*c+16*c*c*u)*q)
    H=h*(1-8*u)+a*Q/(high if Q>=0 else low)
    target=[c+3*r, F(9,25)*(r+k)+F(273,1000), F(63,50)*(r+k)][case]
    if H>target:
        return (1,0,depth)
    assert depth<45,(a,case,X,Y,H,target)
    if r-l>q-p:
        mid=(l+r)/2
        halves=[((l,mid),(p,q)),((mid,r),(p,q))]
    else:
        mid=(p+q)/2
        halves=[(X,(p,mid)),(X,(mid,q))]
    i,j=[certify(a,bound,s,t,case,depth+1) for s,t in halves]
    return (i[0]+j[0],i[1]+j[1],max(i[2],j[2]))

print('case, activity endpoint, radius squared bound, proved cells, skipped, max depth')
for case,lo,hi in [(0,8,8),(1,F(7,2),4),(2,F(7,2),4),(1,4,8),(2,4,8)]:
    bound=F(1,4) if case==0 else (1+F(3,40)*hi)/8
    X=(-k,F(0)) if case==2 else (F(0),half)
    for a in sorted({lo,hi}):
        print(case,a,bound,*certify(a,bound,X,(F(0),bound),case))
