"""SU(N) trace-word color contraction and polynomial MHV identity, from scratch."""
from itertools import permutations,combinations
from collections import Counter
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
import json


def commutator_trace(seq):
    words={(0,):1}
    for u in seq:
        words={k:v for w,s in words.items() for k,v in [(w+(u,),s),((u,)+w,-s)]}
    return {w+(5,):s for w,s in words.items()}


def cycle(w):
    return tuple(w[(w.index(i)+1)%len(w)] for i in range(len(w)))


@lru_cache(None)
def loops(x,y):
    w,v=cycle(x),cycle(tuple(reversed(y)));m=tuple(w[v[i]] for i in range(6));seen=set();n=0
    for i in range(6):
        if i in seen:continue
        n+=1
        while i not in seen:seen.add(i);i=m[i]
    return n


def coefficient(a,b):
    pol=Counter()
    for w,c in a.items():
        for v,d in b.items():pol[loops(w,v)]+=c*d
    assert set(pol)<=set([2,4,6]);assert sum(pol.values())==0
    return [pol[k] for k in [2,4,6]]


def add(p,q,s=1):
    out=p.copy()
    for k,v in q.items():
        out[k]=out.get(k,0)+s*v
        if not out[k]:del out[k]
    return out


def multiply(p,q):
    out=Counter()
    for k,v in p.items():
        for j,w in q.items():out[k+j]+=v*w
    return {k:v for k,v in out.items() if v}


one={0:1}; zero={};var=[{1<<(4*i):1} for i in range(3)]
pts=[(one,zero),(zero,one),(one,one)]+[(one,v) for v in var]
br={(i,j):add(multiply(a,d),multiply(b,c),-1) for i,(a,b) in enumerate(pts) for j,(c,d) in enumerate(pts) if i<j}


def cleared(w):
    pairs=list(zip(w,w[1:]+w[:1]));remain=set(br)-{tuple(sorted(k)) for k in pairs}
    pol={0:(-1)**sum(i>j for i,j in pairs)}
    for pair in sorted(remain):pol=multiply(pol,br[pair])
    return pol


def polarized(p,q):
    # Separate the three anti-holomorphic exponents into the high 12 bits.
    return {k+(j<<12):u*v for k,u in p.items() for j,v in q.items()}


def hermitian_square(poly):
    return multiply(poly,{((k & 4095)<<12)+(k>>12):v for k,v in poly.items()})


def determinant():
    rows=[]
    for u,v in pts:
        hol=[multiply(u,u),multiply(u,v),multiply(v,v)]
        rows.append([polarized(h,b) for h in hol for b in (u,v)])
    out={}
    for perm in permutations(range(6)):
        sign=(-1)**sum(a>b for i,a in enumerate(perm) for b in perm[i+1:]);term=one
        for i,j in enumerate(perm):term=multiply(term,rows[i][j])
        out=add(out,term,sign)
    return out


def main():
    sigma=list(permutations(range(1,5)));words=[commutator_trace(w) for w in sigma];colors=[[coefficient(a,b) for b in words] for a in words]
    p=[cleared((0,)+w+(5,)) for w in sigma]
    rays=[cleared((0,)+w) for w in permutations(range(1,6)) if w[0]<w[-1]]
    leading={}
    for f in rays:leading=add(leading,polarized(f,f))
    det=determinant();sq=hermitian_square(det)
    polys=[{}, {}, {}]
    for i,a in enumerate(p):
        for j,b in enumerate(p):
            q=polarized(a,b)
            for k,h in enumerate(colors[i][j]):polys[k]=add(polys[k],q,h)
    # Full = 2N^4(N^2-1) sum_60 |PT|^2 + 24N^2(N^2-1)|D|^2/|V|^2.
    assert polys[0]==add({},sq,-24)
    assert polys[1]==add(add({},leading,-2),sq,24)
    assert polys[2]==add({},leading,2)
    diag=[colors[i][i] for i in range(24)]
    assert all(c==[0,-16,16] for c in diag)
    result={'chart':['0','infinity','1','x','y','z'],'independent_trace_words_per_ddm_column':len(words[0]),'colors_symbolic_variable':'N','diagonal':diag[0],
        'su3_color_matrix_diagonal':sum(v*3**k for k,v in zip((2,4,6),diag[0])),'leading_unoriented_count':len(rays),'leading_prefactor':'2*N^4*(N^2-1)','determinant_prefactor':'24*N^2*(N^2-1)',
        'su3_leading_prefactor':1296,'su3_determinant_prefactor':1728,'squared_determinant_monomials':len(sq),'residual_polynomial_monomials_by_N_power':[0,0,0],
        'sha256_integer_matrix_coefficients':sha256(json.dumps(colors,separators=(',',':')).encode()).hexdigest()}
    path=Path(__file__).with_name('trace-evidence.json');path.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8');print(result)


if __name__=='__main__':main()
