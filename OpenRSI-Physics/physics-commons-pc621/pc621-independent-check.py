"""Direct spherical-tensor integration for PC-621, without tree-frame identities."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial


def norm(edges):
    return tuple(sorted(tuple(sorted((i,j))) for i,j in edges if i!=j))


@lru_cache(None)
def pairings(neighbours):
    if not neighbours:return (((),1),)
    out=Counter()
    for i in range(1,len(neighbours)):
        edge=norm([(neighbours[0],neighbours[i])])
        rem=neighbours[1:i]+neighbours[i+1:]
        for pairs,num in pairings(rem):
            out[tuple(sorted(edge+pairs))]+=num
    return tuple(out.items())


@lru_cache(None)
def sphere(n,edges):
    # Isotropy gives Wick pairings divided by n(n+2)...; remove one spin at a time.
    if not edges:return Q(1)
    degree=Counter(v for e in edges for v in e)
    if any(k%2 for k in degree.values()):return Q(0)
    v=min(degree,key=lambda u:(degree[u],u))
    rem=tuple(e for e in edges if v not in e)
    nb=tuple(sorted(j if i==v else i for i,j in edges if v in (i,j)))
    denom=1
    for k in range(0,len(nb),2):denom*=n+k
    return sum((m*sphere(n,tuple(sorted(rem+pairs))) for pairs,m in pairings(nb)),Q(0))/denom


def interval(lo,hi=None):return (Q(lo),Q(hi if hi is not None else lo))
def mult(a,b):
    v=[x*y for x in a for y in b]
    return min(v),max(v)
def minus(a,b):return a[0]-b[1],a[1]-b[0]
def div(a,b):
    assert b[0]>0
    return mult(a,(1/b[1],1/b[0]))


def integral(n,couplings,f,K):
    s=sum((j for _,j in couplings),Q(0))
    assert s<=1
    total=Q(0)
    for k in range(K+1):
        for idx in combinations_with_replacement(range(len(couplings)),k):
            weight=Q(1);extra=[]
            for i,m in Counter(idx).items():
                e,j=couplings[i];weight*=j**m/factorial(m);extra.extend([e]*m)
            if weight:total+=weight*sphere(n,norm(list(f)+extra))
    tail=3*s**(K+1)/factorial(K+1) # exp(s) < 3
    return total-tail,total+tail


def audit(n,J,F,G,alpha,beta,degree=9):
    z=integral(n,J,(),degree)
    f=div(integral(n,J,F,degree),z);g=div(integral(n,J,G,degree),z)
    fg=div(integral(n,J,F+G,degree),z)
    cov=minus(fg,mult(f,g))
    # Check the RHS separately on its one-edge integrals.
    p,q,r=(Q(1),Q(1)),(Q(1),Q(1)),(Q(1),Q(1))
    for ((e,j),a,b) in zip(J,alpha,beta):
        edge=(((0,1),j),);zz=integral(n,edge,(),degree)
        def moment(k):return div(integral(n,edge,((0,1),)*k,degree),zz)
        p=mult(p,moment(a+b));q=mult(q,moment(a));r=mult(r,moment(b))
    return cov,minus(p,mult(q,r))


if __name__=='__main__':
    S=[(0,i) for i in range(1,5)];A=((1,2),(3,4));B=((1,3),(2,4))
    cases=[
      ('crossed-star',3,list(zip(S,map(Q,['1/8','1/7','1/6','1/5']))),A,B,[1]*4,[1]*4),
      ('crossed-star-with-bonds',5,list(zip(S,map(Q,['1/8','1/7','1/6','0']))),
       A+((0,1),),B+((0,3),),[2,1,1,1],[1,1,2,1]),
      ('crossed-chain-zero-J',7,[((0,1),Q(0)),((1,2),Q(0)),((2,3),Q(0))],
       ((0,2),(2,3)),((1,3),(0,1)),[1,1,1],[1,1,1]),
      ('zero-edge-odd',4,list(zip(S,map(Q,['0','1/6','1/6','0']))),((1,2),),((2,3),),[1,1,0,0],[0,1,1,0]),
      ('disjoint-through-center',3,list(zip(S,map(Q,['1/8','1/7','1/6','1/5']))),((1,2),),((3,4),),[1,1,0,0],[0,0,1,1]),
      ('odd-bond-powers',3,[((0,1),Q(1,3))],((0,1),)*3,((0,1),)*5,[3],[5])]
    for name,n,J,F,G,a,b in cases:
        cov,lower=audit(n,J,F,G,a,b)
        strict=any(i*j for i,j in zip(a,b)) and all(c or (i+j)%2==0 for (_,c),i,j in zip(J,a,b))
        if strict:assert cov[0]>0
        else:assert cov[0]<=0<=cov[1]
        assert cov[1]>=lower[0]
        if name=='crossed-chain-zero-J':assert cov==(Q(1,n**3),)*2
        print(name,'n=',n,'cov=',[f'{float(t):.12g}' for t in cov],
              'bound=',[f'{float(t):.12g}' for t in lower])
