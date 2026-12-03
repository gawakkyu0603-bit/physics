"""Verify the released SOS identity at an unisolvent grid with exact integer arithmetic."""
from itertools import permutations, combinations, combinations_with_replacement, product
from functools import cache, reduce
from math import prod,lcm
from fractions import Fraction
from pathlib import Path
import json
import numpy as np

root=Path(__file__).resolve().parent
perms=np.array(list(permutations(range(6))),dtype=int)
grid=list(product((-1,0,1,2),repeat=3))


@cache
def webs(ds):
    if sum(ds)==0:return [()]
    first=next(i for i,v in enumerate(ds) if v)
    result=[]
    for ending in combinations_with_replacement(range(first+1,6),ds[first]):
        if any(ending.count(i)>ds[i] for i in ending):continue
        nxt=list(ds);nxt[first]=0
        for i in ending:nxt[i]-=1
        lhs=tuple((first,i) for i in ending)
        for rhs in webs(tuple(nxt)):
            if not any(a<i<b<j for a,b in lhs for i,j in rhs):result.append(lhs+rhs)
    return result


def brackets(p):
    v=[(1,z) for z in (0,1,*p)]+[(0,1)]
    return np.array([[x*b-y*a for a,b in v] for x,y in v],dtype=np.int64)


Z=np.array([brackets(p) for p in grid])


def graph(web):
    y=np.ones((720,64),dtype=np.int64)
    for a,b in web:y*=Z[:,perms[:,a],perms[:,b]].T
    return y


def base():
    edges=set(combinations(range(6),2));V=[]
    for p in permutations(range(5)):
        if p[0]>=p[-1]:continue
        q=(*p,5);edges_c={tuple(sorted(t)) for t in zip(q,q[1:]+q[:1])}
        V.append(prod(Z[:,a,b] for a,b in edges-edges_c))
    single=np.array(V,dtype=np.int64)
    assert 60*int(np.abs(single).max())**2<2**63
    S=single.T@single
    M=np.zeros((64,64),dtype=np.int64)
    for i,z in enumerate(grid):
        for j,w in enumerate(grid):
            M[i,j]=sum((w[a]-z[a])*(w[b]-z[b])*(z[b]-z[a])*z[c]*(z[c]-1)
                       for a,b,c in ((0,1,2),(1,2,0),(2,0,1)))
    assert int(np.abs(S).max())+8*int(np.abs(M).max())**2<2**63
    return S-8*M*M.T


def certify(record):
    head=base();den=lcm(*(Fraction(q['weight']).denominator for q in record))
    result=head.astype(object)*den
    for q in record:
        ds=tuple(q['pattern']);hs=webs(tuple(3-i for i in ds));as_=webs(ds);wid=len(as_)
        F=np.zeros((720,64,64),dtype=np.int64)
        partial_sum_bound=0
        for i,coef in q['coefficients'].items():
            x,y=divmod(int(i),wid)
            H=graph(hs[x]);A=graph(as_[y])
            partial_sum_bound+=abs(coef)*int(np.abs(H).max())*int(np.abs(A).max())
            assert partial_sum_bound<2**63
            F+=coef*H[:,:,None]*A[:,None,:]
        assert int(np.abs(F).max())**2*720<2**63
        sq=(F*F.transpose(0,2,1)).sum(axis=0)
        a=Fraction(q['weight']);assert a>0
        result-=int(a*den)*sq.astype(object)
    wrong=sum(v!=0 for v in result.flat)
    assert wrong==0,f'Polynomial grid discrepancies: {wrong}'
    out=dict(denominator=den,chirality_grid=[-1,0,1,2],independent_variables=6,
             degree_bound_per_variable=3,grid_points=4096,orbit_permutations=720,
             positive_weights=[q['weight'] for q in record],max_absolute_discrepancy=0)
    (root/'sos-verification.json').write_text(json.dumps(out,indent=2)+'\n');print(out)


if __name__=='__main__':certify(json.loads((root/'sos-candidate.json').read_bytes()))
