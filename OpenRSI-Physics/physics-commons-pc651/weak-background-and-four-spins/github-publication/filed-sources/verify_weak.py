"""Weak-background Ising gap tests using Gibbs-symmetrized rate-one single-site heat bath."""
from pathlib import Path
import argparse
import json
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
from itertools import combinations
from functools import lru_cache
from math import sqrt
import numpy as np
from scipy.linalg import eigh

@lru_cache(None)
def cube(n):
    # One representative per spin-reversal pair, extension with the odd sign.
    count=1<<(n-1)
    reps=np.arange(count)
    x=np.where((reps[:,None]>>np.arange(n))&1, 1., -1.)
    destinations=[]
    for i in range(n):
        y=reps^(1<<i)
        destinations.append((np.where(y<count,y,((1<<n)-1)^y),np.where(y<count,1.,-1.)))
    return reps,x,destinations

def matrix(a,t,u,v,extra=0):
    n=len(a); rep,x,moves=cube(n)
    j=t*a.copy()
    j[u,v]+=extra;j[v,u]+=extra
    h=x@j
    m=np.tanh(h);q=1./np.cosh(h)
    dim=len(rep)
    H=np.zeros((dim,dim));D=np.zeros_like(H)
    H[rep,rep]=np.sum((1-x*m)/2,axis=1)
    for i,(y,sgn) in enumerate(moves):
        H[rep,y]-=sgn*q[:,i]/2
        if i in (u,v):
            k=v if i==u else u
            D[rep,rep]-=x[:,i]*q[:,i]**2*x[:,k]/2
            D[rep,y]+=sgn*q[:,i]*m[:,i]*x[:,k]/2
    assert np.allclose(H,H.T) and np.allclose(D,D.T)
    return H,D

def top(a):
    lam,x=eigh(a)
    v=x[:,-1]; v*=np.sign(v.sum())
    assert np.min(v)>0
    return lam[-1],lam[-1]-lam[-2],v

def certified(a,t,u,v):
    d=a.sum(axis=1);E=d.sum()/2;C=(d@d)/4; eta=t*E
    rho,delta,p=top(a)
    if eta>=1 or t*C>=delta:return False
    b=2-2*eta;D=C+E**2/b
    error=2*sqrt((t*D/(delta-t*C))**2+(eta/b)**2)+t*(d[u]+d[v])/2
    return bool(error<2*p[u]*p[v])

def threshold(a,u,v):
    lo=0;hi=1
    while certified(a,hi,u,v):hi*=2
    for _ in range(90):
        mid=(lo+hi)/2
        if certified(a,mid,u,v):lo=mid
        else:hi=mid
    return lo

def cubic_and_direction(a,u,v):
    # Differentiate the normalized Perron vector using the spectral resolution.
    ev,vec=eigh(a);rho=ev[-1];p=vec[:,-1];p*=np.sign(p.sum())
    edge=np.zeros_like(a);edge[u,v]=edge[v,u]=1
    dp=vec[:,:-1]@((vec[:,:-1].T@edge@p)/(rho-ev[:-1]))
    dr=p@edge@p
    sq=(a*a).sum(axis=1);ds=2*(a*edge).sum(axis=1)
    c=rho*(sq@(p*p))-2*(p@(a**3)@p)/3
    dc=dr*(sq@(p*p))+rho*(ds@(p*p)+2*sq@(p*dp))-2*(2*dp@(a**3)@p+p@(3*a*a*edge)@p)/3
    return float(c),float(dc)

def slope(a,t,u,v):
    h,d=matrix(a,t,u,v)
    lam,vec=eigh(h,subset_by_index=[0,1]);f=vec[:,0]
    return float(lam[0]),float(lam[1]-lam[0]),float(f@d@f)

def graph(n,edges):
    a=np.zeros((n,n))
    for i,j,w in edges:a[i,j]=a[j,i]=w
    return a

def run(output_path=None):
    hand={
      'K4 minus one bond':(graph(4,[(i,j,1.) for i,j in combinations(range(4),2) if (i,j)!=(0,1)]),0,1),
      'weakly coupled triangles':(graph(6,[(0,1,1),(1,2,1),(0,2,1),(3,4,.999),(4,5,.999),(3,5,.999),(2,3,.002)]),0,5),
      'strong triangle with a weak tail':(graph(6,[(0,1,1.7),(1,2,1.1),(0,2,.9),(2,3,.4),(3,4,.15),(4,5,.1)]),0,5),
    }
    hand_results={}
    for name,(a,u,v) in hand.items():
        rho,delta,p=top(a); limit=-2*p[u]*p[v]; tau=threshold(a,u,v)
        rows=[]
        for t in (min(tau/2,1e-4),1e-3,.01,.1,.5,1.,2.):
            g,sep,m=slope(a,t,u,v)
            jstep=1e-5
            h1,_=matrix(a,t,u,v,jstep)
            fwd=(eigh(h1,subset_by_index=[0,0],eigvals_only=True)[0]-g)/jstep
            rows.append(dict(t=t,gap=g,cluster_separation=sep,slope=m,finite_difference=fwd))
            if t>0 and certified(a,t,u,v):assert m<0
        c,dc=cubic_and_direction(a,u,v)
        hand_results[name]=dict(perron_slope=float(limit),adjacency_gap=float(delta),sufficient_threshold=tau,cubic_gap_coefficient=c,quadratic_slope_coefficient=dc,values=rows)
        print(name,'limit',f'{limit:.9g}','guaranteed range below',f'{tau:.8g}','predicted slope correction',f'{dc:.8g}','observed at t=.001',f"{(rows[1]['slope']-limit)/(.001**2):.8g}")
    rng=np.random.default_rng(6510312); tally={'positive_above_1e-8':0,'negative_below_minus_1e-8':0,'within_1e-8':0,'unresolved_gap_separation':0}
    maxs=-np.inf
    for n in range(4,9):
        pairs=list(combinations(range(n),2))
        for z in range(28):
            perm=rng.permutation(n); tree={tuple(sorted((int(perm[i]),int(perm[rng.integers(0,i)])))) for i in range(1,n)}
            absent=[p for p in pairs if p not in tree];u,v=absent[rng.integers(len(absent))]
            edges=tree|{p for p in absent if p!=(u,v) and rng.random()<.45}
            a=graph(n,[(i,j,float(np.exp(rng.uniform(-3,1.2)))) for i,j in sorted(edges)])
            for t in (.002,.04,.25,1.,2.):
                g,sep,d=slope(a,t,u,v)
                if sep<1e-9:tally['unresolved_gap_separation']+=1;continue
                maxs=max(maxs,d)
                tally['positive_above_1e-8' if d>1e-8 else 'negative_below_minus_1e-8' if d<-1e-8 else 'within_1e-8']+=1
    result=dict(hand=hand_results,random=tally,samples=700,max_resolved_numerical_slope=float(maxs))
    if output_path is not None:
        output_path.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print('Random ensembles, 700 samples:',tally,'largest reported slope:',float(maxs))

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, help="Write the computed diagnostics to this JSON file")
    run(parser.parse_args().output)
