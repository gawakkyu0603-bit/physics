"""Rational fixed-terminal kernel test on a two-terminal Wheatstone network."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path

spec=spec_from_file_location('spins',Path(__file__).with_name('pc621-independent-check.py'))
check=module_from_spec(spec);spec.loader.exec_module(check)


@lru_cache(None)
def integrate_internal(n,edges):
    deg=Counter(v for e in edges for v in e if v not in (0,1))
    if not deg:return ((len(edges),Q(1)),)
    if any(x%2 for x in deg.values()):return ()
    v=min(deg,key=lambda u:(deg[u],u))
    rem=tuple(e for e in edges if v not in e);nb=tuple(sorted(i if j==v else j for i,j in edges if v in (i,j)))
    denom=1
    for k in range(0,len(nb),2):denom*=n+k
    out=Counter()
    for pairs,count in check.pairings(nb):
        for power,val in integrate_internal(n,tuple(sorted(rem+pairs))):
            out[power]+=count*val/denom
    return tuple(out.items())


def polynomial(n,J,degree):
    res=Counter()
    for k in range(degree+1):
        for ii in combinations_with_replacement(range(len(J)),k):
            weight=Q(1);edges=[]
            for i,m in Counter(ii).items():
                e,j=J[i];weight*=j**m/factorial(m);edges.extend([e]*m)
            if weight:
                for p,v in integrate_internal(n,check.norm(edges)):res[p]+=weight*v
    return res


def kernel(n,J):
    K=9;s=sum(v for _,v in J);assert s<=1
    co=polynomial(n,J,K);err=3*s**(K+1)/factorial(K+1)
    values=[]
    for v in map(Q,['-1','-1/2','0','1/2','1']):
        val=sum(c*v**k for k,c in co.items())
        values.append((val-err,val+err))
    return values


if __name__=='__main__':
    # Two parallel two-edge paths with their interior vertices joined.
    edges=[(0,2),(2,1),(0,3),(3,1),(2,3)]
    for n in (3,5):
        J=list(zip(edges,map(Q,['1/8','1/6','1/7','1/9','1/5'])))
        values=kernel(n,J);assert all(a[1]<b[0] for a,b in zip(values,values[1:]))
        bhalf=check.div(values[3],values[1]);bone=check.div(values[4],values[0])
        assert bhalf[0]>1 and bone[0]>bhalf[1]
        print('Wheatstone',n,[tuple(round(float(x),10) for x in s) for s in values])
        print('ratio at r=1/2 and 1',float(bhalf[0]),float(bone[0]))
        zero=list(zip(edges,map(Q,['0','1/6','0','1/9','1/5'])))
        co=polynomial(n,zero,9)
        assert all(k==0 for k in co)
        print('disconnected positive subgraph: only constant coefficients through degree 9',n)
