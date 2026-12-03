"""Independent PC-651 enumeration with local conditional rates and parity spectrum."""
from collections import Counter
from itertools import combinations,permutations
import json
import numpy as np
import scipy.linalg as la
from scipy.special import expit, logit


def spectrum(n, couplings):
    size=1<<n
    labels=np.arange(size)
    spins=2*((labels[:,None]>>np.arange(n))&1)-1
    fields=np.zeros((size,n))
    exponent=np.zeros(size)
    for (u,v),val in couplings.items():
        fields[:,u]+=val*spins[:,v]
        fields[:,v]+=val*spins[:,u]
        exponent+=val*spins[:,u]*spins[:,v]
    mass=np.exp(exponent-exponent.max())
    mass/=sum(mass)
    # Rates from the conditional spin mean, with no use of the tested harmonic form.
    rates=expit(-2*spins*fields)
    minus=np.diag(np.sum(rates,axis=1))
    for u in range(n):
        minus[labels,labels^(1<<u)]=-rates[:,u]
    balanced=np.sqrt(mass[:,None]/mass[None,:])*minus
    assert np.max(np.abs(balanced-balanced.T))<2e-12
    with_opposite=balanced[:size//2,::-1][:,:size//2]
    odd=balanced[:size//2,:size//2]-with_opposite
    even=balanced[:size//2,:size//2]+with_opposite
    lowest_odd=float(la.eigvalsh(odd,subset_by_index=[0,0])[0])
    full=float(la.eigvalsh(balanced,subset_by_index=[1,1])[0])
    next_even=float(la.eigvalsh(even,subset_by_index=[1,1])[0])
    assert abs(min(lowest_odd,next_even)-full)<2e-11
    return lowest_odd,full


def pbase(n, couplings,edge):
    # Different formula from the conditional rate construction.
    plus=0.0
    minus=0.0
    for s in range(1<<n):
        term=sum(v*(1-2*(((s>>i)^(s>>j))&1)) for (i,j),v in couplings.items())
        w=np.exp(term)
        if ((s>>edge[0])^(s>>edge[1]))&1:
            minus+=w
        else:
            plus+=w
    return plus/(plus+minus)


def graphs_up_to_five():
    for n in range(2,6):
        edges=list(combinations(range(n),2))
        index={e:i for i,e in enumerate(edges)}
        seen=set()
        for mask in range(1,1<<len(edges)):
            if mask in seen:
                continue
            subset=[e for i,e in enumerate(edges) if mask&(1<<i)]
            yield n,subset
            for perm in permutations(range(n)):
                seen.add(sum(1<<index[tuple(sorted((perm[u],perm[v])))] for u,v in subset))


def is_bridge(edge,edges):
    reached={edge[0]}
    while True:
        previous=len(reached)
        for (i,j) in edges:
            if (i,j)!=edge and (i in reached or j in reached):
                reached.update((i,j))
        if len(reached)==previous:
            break
    return edge[1] not in reached


def main():
    graphs=list(graphs_up_to_five())
    graphs += [(6,[(0,1),(1,2),(0,2),(2,3),(3,4),(3,5),(4,5)]),
               (6,[(i,j) for i in range(2) for j in range(2,6)])]
    rng=np.random.default_rng(6511203)
    totals=Counter()
    errors=Counter()
    example=[]
    for n,edges in graphs:
        bridges={e for e in edges if is_bridge(e,edges)}
        for tested in edges:
            for signed in (False, True):
                couplings={e:float(rng.choice([-1,-.4,0,.25,1.1] if signed else [0,.2,.7,1.4]))
                           for e in edges if e!=tested}
                p0=pbase(n,couplings,tested)
                p_grid=np.arange(.05,1,.05)
                gaps=[]
                for p in p_grid:
                    t=(logit(p)-logit(p0))/2
                    odd,full=spectrum(n,{**couplings,tested:t})
                    totals['spectra']+=1
                    gaps.append(odd)
                    if not signed and t>=0:
                        errors['ferro_odd_full']=max(errors['ferro_odd_full'],abs(odd-full))
                        totals['ferromagnetic_equalities']+=1
                g0=np.asarray(gaps)
                for k in range(1,len(g0)-1):
                    # Quasiconcavity fails precisely at a valley strictly below a point on either side.
                    bad=min(max(g0[:k]),max(g0[k+1:]))-g0[k]
                    errors['quasiconcavity']=max(errors['quasiconcavity'],bad)
                totals['lines']+=1
                if tested in bridges:
                    assert abs(p0-.5)<1e-13
                    errors['gauge']=max(errors['gauge'],float(np.max(np.abs(g0-g0[::-1]))))
                    errors['bridge_monotonicity']=max(errors['bridge_monotonicity'],float(np.max(np.diff(g0[9:]))))
                    totals['bridge_lines']+=1
    tri={(0,1):0.8,(1,2):0.9}
    for t in (-0.7,0.0,0.7):
        odd,full=spectrum(3,{**tri,(0,2):t})
        example.append({'J':t,'odd':odd,'gap':full})
    assert max(errors.values())<2e-11
    report={'graphs':len(graphs),'counts':dict(totals),'maximum_numerical_residuals':dict(errors),
            'nonbridge_triangle':example,'random_seed':6511203}
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
