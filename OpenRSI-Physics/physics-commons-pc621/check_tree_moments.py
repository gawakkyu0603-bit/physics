"""Exact physical-spin controls plus a reproducible finite-coupling search."""
from collections import defaultdict, Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import prod
from random import Random
from decimal import Decimal, localcontext
import json
from tree_moments import evaluate, uniform, moment


def spherical_integral(n,dots):
    return uniform_phys(n, tuple(sorted(tuple(sorted(e)) for e in dots)))


@lru_cache(None)
def coordinate_moment(n,exps):
    if any(x%2 for x in exps):return Fraction(0)
    return Fraction(prod(prod(range(1,x,2)) for x in exps),
                    prod(n+2*i for i in range(sum(exps)//2)))


@lru_cache(None)
def uniform_phys(n,dots):
    touched=sorted({v for e in dots for v in e})
    if not dots:return Fraction(1)
    totals={v:sum(v in e for e in dots) for v in touched}
    if any(c%2 for c in totals.values()):return Fraction(0)
    answer=0
    for paint in product(range(n),repeat=len(dots)):
        degrees={v:[0]*n for v in touched}
        for (v,w),j in zip(dots,paint):
            degrees[v][j]+=1;degrees[w][j]+=1
        answer+=prod(coordinate_moment(n,tuple(degrees[v])) for v in touched)
    return answer


def direct_poly(n,edges,dots):
    active=[(e,c) for e,c in edges.items() if c]
    answer=0
    for mask in range(1<<len(active)):
        added=[]; coefficient=1
        for i,(e,c) in enumerate(active):
            if mask>>i&1:
                added.append(e);coefficient*=c
        answer+=coefficient*spherical_integral(n,dots+added)
    return answer


def path_between(edges,a,b):
    adj=defaultdict(list)
    for u,v in edges:adj[u].append(v);adj[v].append(u)
    stack=[(a,[a])]
    while stack:
        v,path=stack.pop()
        if v==b:return tuple(path)
        stack.extend((w,path+[w]) for w in adj[v] if w not in path)
    raise ValueError("disconnected")


def sample(rng,edges,maxpaths):
    used=set();out=[];vs=sorted({v for e in edges for v in e})
    for _ in range(maxpaths):
        a,b=rng.sample(vs,2)
        p=path_between(edges,a,b);es={tuple(sorted((i,j))) for i,j in zip(p,p[1:])}
        if not (used & es):out.append(p);used|=es
    return out


def dots(paths,powers):
    return [(p[0],p[-1]) for p in paths]+[e for e,d in powers.items() for _ in range(d)]


def main():
    rng=Random(621)
    length=1500
    chain={(v,v+1):0 for v in range(length)}
    common_path=[tuple(range(length+1))]
    chain_result=evaluate(3,chain,common_path,common_path,{},{},lambda e,k:uniform(3,k))
    assert chain_result["cov"]==Fraction(1,3)
    assert chain_result["free_components"]==length-1
    assert chain_result["lower"]==Fraction(1,3)**length
    exact=0
    for n in (3,4):
        for _ in range(28):
            es={(rng.randrange(i),i):Fraction(0) for i in range(1,4)}
            for j,e in enumerate(es):es[e]=rng.choice((Fraction(0),Fraction(1,4),Fraction(3,4))) if j<2 else Fraction(0)
            a,b=({rng.choice(list(es)):rng.randrange(2)} for _ in range(2))
            P,Q=sample(rng,es,2),sample(rng,es,2)
            left,right=dots(P,a),dots(Q,b)
            if len(left+right)>6:continue
            M=lambda e,k:uniform(n,k)+es[e]*uniform(n,k+1)
            r=evaluate(n,es,P,Q,a,b,M)
            f,g,fg=[direct_poly(n,es,part) for part in [left,right,left+right]]
            assert (f,g,fg)==(r["mean_f"],r["mean_g"],r["joint"])
            assert r["cov"]>=r["lower"]>=0
            exact+=1
    with localcontext() as ctx:
        ctx.prec=65
        es={(0,k):Decimal(1)/j for k,j in enumerate([8,7,6,5],1)}
        P=[(1,0,2),(3,0,4)];Q=[(1,0,3),(2,0,4)]
        r=evaluate(3,es,P,Q,{},{},lambda e,k:moment(3,es[e],k))
        means=[(2*j).exp()/((2*j).exp()-1)*2-1-1/j for j in es.values()]
        second=[1-2*v/j for v,j in zip(means,es.values())]
        physical=prod(second)+prod(1-v for v in second)/8-prod(means)**2
        assert abs(r["cov"]-physical)<Decimal('1e-58') and r["free_components"]==1
        extreme=0;positive=0;zeros=0;increment=0
        for _ in range(2200):
            size=rng.randrange(3,14);n=rng.randrange(3,9)
            es={(rng.randrange(i),i):rng.choice((Decimal(0),Decimal('0.25'),Decimal(1),Decimal(3))) for i in range(1,size)}
            a,b=({e:(rng.randrange(1,5) if rng.random()<0.16 else 0) for e in es} for _ in range(2))
            P,Q=sample(rng,es,5),sample(rng,es,5)
            r2=evaluate(n,es,P,Q,a,b,lambda e,k:moment(n,es[e],k))
            paths=lambda family:Counter(tuple(sorted((i,j))) for p in family for i,j in zip(p,p[1:]))
            pp,qq=paths(P),paths(Q)
            good=all(j>0 or (a[e]+b[e]+pp[e]+qq[e])%2==0 for e,j in es.items())
            shared=any((a[e]+pp[e])*(b[e]+qq[e]) for e in es)
            assert r2["cov"]+Decimal('1e-60')>=r2["lower"]>=-Decimal('1e-60')
            if shared and good:assert r2['cov']>0;positive+=1
            else:assert abs(r2['cov'])<Decimal('1e-60');zeros+=1
            extra=r2['cov']-r2['lower']
            if good and r2['free_components']:
                assert extra>0;increment+=1
            else:assert abs(extra)<Decimal('1e-60')
            extreme=max(extreme,r2['free_components'])
        print(json.dumps(dict(exact_rational_physical_cases=exact,exact_kernel="1+c*dot on each edge",
             exact_chain_edges=length,exact_chain_joint=str(chain_result["joint"]),
             exponential_star_covariance=str(physical),exponential_star_lower=str(r["lower"]),
             exponential_tree_cases=positive+zeros,strictly_positive=positive,
             predicted_zero=zeros,positive_angular_remainders=increment,max_free_components=extreme),indent=2))


if __name__=="__main__":main()
