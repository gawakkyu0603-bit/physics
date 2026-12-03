"""Independent full expansion of the orbit SOS into exact bivariate coefficients."""
from collections import Counter
from functools import cache
from itertools import combinations,permutations
from fractions import Fraction
from math import prod,lcm
from pathlib import Path
import argparse,hashlib,json

PAIRS=tuple(combinations(range(6),2)); PERMS=tuple(permutations(range(6)))
EDGE={e:i for i,e in enumerate(PAIRS)}


@cache
def basis(degree):
    """Enumerate all multigraphs by multiplicity vector, then select non-crossing ones."""
    answer=[]
    def search(k,ds,g):
        if not any(ds):
            answer.append(g);return
        if k==15:return
        i,j=PAIRS[k]
        if i and any(ds[:i]):return
        for count in range(min(ds[i],ds[j])+1):
            new=ds.copy();new[i]-=count;new[j]-=count
            if count and any(a<i<b<j or i<a<j<b for a,b in g):continue
            search(k+1,new,g+((i,j),)*count)
    search(0,list(degree),())
    return sorted(answer)


@cache
def poly(g):
    """Sparse cubic in each of the three free coordinates, encoded base four."""
    ans={0:1}
    # λ=(1,0),(1,1),(1,x),(1,y),(1,z),(0,1).
    shift=(None,0,1,4,16,None)
    for edge in g:
        i,j=PAIRS[edge]
        if j==5:continue # <i,infinity> = 1
        new=Counter()
        for k,v in ans.items():
            new[k+shift[j]]+=v
            if i:new[k+shift[i]]-=v
        ans={k:v for k,v in new.items() if v}
    assert all(0<=k<64 for k in ans)
    return tuple(ans.items())


def relabel(web,p):
    sign=1;g=[]
    for i,j in web:
        a,b=p[i],p[j]
        if a>b:a,b=b,a;sign=-sign
        g.append(EDGE[(a,b)])
    return sign,tuple(sorted(g))


def target(den):
    # Start from the prior MPX colour expression directly; no Segre determinant,
    # no source Gram matrix, no interpolation nodes, and no floating arithmetic.
    V=range(6);C={}
    for tail in permutations(range(1,6)):
        if tail[0]>tail[-1]:continue
        w=(0,)+tail;edges=tuple(zip(w,w[1:]+w[:1]))
        used=frozenset(EDGE[tuple(sorted(e))] for e in edges)
        C[used]=((-1)**sum(a>b for a,b in edges),tuple(i for i in range(15) if i not in used))
    # 3(S−8|F|²) = 3 Σ|N_C|² − 8 Σ_{C<D} Re(N_C conjugate(N_D)).
    # For a symmetric ordered pair, each tensor entry gets −4.
    result=Counter()
    for s,g in C.values():result[g,g]+=3*den
    for (a,(s,g)),(b,(t,h)) in combinations(C.items(),2):
        if a&b:continue
        result[g,h]-=4*den*s*t;result[h,g]-=4*den*s*t
    return result,den


def audit(path):
    raw=path.read_bytes();rec=json.loads(raw)
    weights=[Fraction(q['weight']) for q in rec]
    assert rec and min(weights)>0
    den=lcm(*(v.denominator for v in weights))
    # Combine orbit-equivalent graph pairs with arbitrary precision integers first.
    terms,_=target(den)
    for row,weight in zip(rec,weights):
        ds=tuple(row['pattern']);assert len(ds)==6 and all(0<=u<=3 for u in ds)
        hb=basis(tuple(3-u for u in ds));ab=basis(ds);forms=[]
        for pos,a in row['coefficients'].items():
            assert type(a) is int
            i,j=divmod(int(pos),len(ab));assert i>=0
            forms.append((a,hb[i],ab[j]))
        w=-3*int(den*weight)
        for sigma in PERMS:
            parts=[(a,*relabel(h,sigma),*relabel(b,sigma)) for a,h,b in forms]
            for a,sh,h,sb,b in parts:
                for c,sk,k,sd,d in parts:
                    g=tuple(sorted(h+d));g1=tuple(sorted(b+k))
                    terms[g,g1]+=w*a*c*sh*sb*sk*sd
    # Expand each remaining graph-pair contribution in both sets of 3 variables.
    coeff=Counter()
    for (g,h),a in terms.items():
        if a:
            for i,b in poly(g):
                for j,d in poly(h):coeff[i,j]+=a*b*d
    discrepancies=[(key,val) for key,val in coeff.items() if val]
    assert not discrepancies,discrepancies[:5]
    return {'input_sha256':hashlib.sha256(raw).hexdigest(),'weights':[str(x) for x in weights],
            'lcm_denominators':den,'permutations':len(PERMS),'coefficient_slots':4096,
            'coefficients_with_nonzero_discrepancy':len(discrepancies),
            'nonzero_graph_pair_aggregates':sum(bool(v) for v in terms.values()),
            'method':'exact orbit aggregation and signed monomial expansion of MPX cubic web pairs'}


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('certificate',type=Path)
    parser.add_argument('--log',type=Path);args=parser.parse_args()
    result=audit(args.certificate);data=json.dumps(result,indent=2)+'\n'
    if args.log:args.log.write_text(data,encoding='utf8')
    print(data)
