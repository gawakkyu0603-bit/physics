"""Exhaustive small-size independent test of the corrected circulant formula.

This numerical regression uses exact cyclotomic reduction for zero eigenvalues.
The mathematical argument and the 100-bit Arb certificate are separate.
"""
import json
import math
import os
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np


def reduce(poly, divisor):
    poly=poly.copy()
    while len(poly)>=len(divisor):
        v=poly[-1];shift=len(poly)-len(divisor)
        for j,d in enumerate(divisor):poly[shift+j]-=v*d
        assert not poly.pop()
    return poly


def divide(poly, divisor):
    poly=poly.copy();out=[0]*(len(poly)-len(divisor)+1)
    while len(poly)>=len(divisor):
        v=poly[-1];shift=len(poly)-len(divisor);out[shift]=v
        for j,d in enumerate(divisor):poly[shift+j]-=v*d
        assert not poly.pop()
    assert not any(poly);return out


def cyclotomics(limit):
    result={}
    for n in range(1,limit+1):
        v=[-1]+[0]*(n-1)+[1]
        for d in range(1,n):
            if n%d==0:v=divide(v,result[d])
        result[n]=v
    return result


def is_exact_zero(n,p,h,shifts,phi):
    coeff=[0]*n
    for s in shifts:
        for exponent in (p*s,-p*s):coeff[exponent%n]+=2
        for exponent in ((p+h)*s,(p-h)*s,(-p+h)*s,(-p-h)*s):coeff[exponent%n]-=1
    return not any(reduce(coeff,phi))


def expected(m,k):
    cost=lambda j: (c:=math.cos(2*math.pi*j/m))*(c-1)
    S=0
    for b in range(1,m//2+1):
        if S+cost(b)>-1e-12 and b>m/4:break
        S+=cost(b)
    z=-k*S/cost(b);r=math.ceil(z-1e-10)-1
    B=k*(2*b-1)-1+2*r
    corrected=m%2==0 and k%2==1 and cost(b)*(z-r)>1+1e-10
    return B,B+int(corrected)


def run(limit):
    rings=cyclotomics(limit);pairs=cases=exact_zeros=0;corrections=[]
    for n in range(5,limit+1):
        for p in range(1,n//5+1):
            if n%p:continue
            m=n//p; never_hurts=[];choices=[];hs=np.arange(1,n)
            for i in range(1,n//2+1):
                orbit=[i] if 2*i==n else [i,n-i]
                # Decide signs from exact rational positions on the circle.
                r=min(i%m,(-i)%m)
                (never_hurts if 4*r<=m else choices).append(orbit)
            fm=lambda s:np.cos(2*np.pi*p*s/n)*(1-np.cos(2*np.pi*hs*s/n))
            base=[s for orbit in never_hurts for s in orbit]
            lambdas=sum(fm(s) for s in base)
            inc=np.array([sum(fm(s) for s in orbit) for orbit in choices])
            sizes=np.array([len(orbit) for orbit in choices]);best=-1
            lookup=np.arange(len(choices));pairs+=1;B,want=expected(m,p)
            for begin in range(0,1<<len(choices),2048):
                end=min(begin+2048,1<<len(choices));cases+=end-begin
                on=((np.arange(begin,end)[:,None]>>lookup)&1)
                degrees=len(base)+on@sizes
                eig=lambdas+on@inc
                for r in np.flatnonzero((degrees>best)&(eig.min(axis=1)>-1e-8)):
                    if degrees[r]<=best:continue
                    ambiguous=np.flatnonzero(abs(eig[r])<=1e-8)
                    if len(ambiguous):
                        shifts=base+[s for j in np.flatnonzero(on[r]) for s in choices[j]]
                        assert any(is_exact_zero(n,p,int(h)+1,shifts,rings[n]) for h in ambiguous), (n,p,shifts)
                        exact_zeros+=1;continue
                    best=int(degrees[r])
            assert best==want,(n,p,best,want)
            if best>B:corrections.append([n,p,B,best])
    return dict(max_n=limit,parameter_pairs=pairs,enumerated_saturated_graphs=cases,
                ambiguous_candidates_rejected_by_exact_zero=exact_zeros,corrected_cases=corrections)


if __name__=='__main__':
    result=run(48);print(result)
    (Path(__file__).resolve().parent/'review-circulants.json').write_text(json.dumps(result,indent=2)+'\n')
