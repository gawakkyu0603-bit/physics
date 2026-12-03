"""Test the harmonic forest identity directly by integration over sphere spins."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from importlib.util import module_from_spec,spec_from_file_location
from math import factorial
from pathlib import Path

spec=spec_from_file_location('sphere_integrals',Path(__file__).resolve().parents[1]/'pc621-independent-check.py')
ind=module_from_spec(spec);spec.loader.exec_module(ind)
deg=11


@lru_cache(None)
def zonal(n,l):
    if l==0:return (Q(1),)
    if l==1:return (Q(0),Q(1))
    a=zonal(n,l-1);b=zonal(n,l-2);k=l-1
    arr=[Q(0)]*(l+1)
    for i,c in enumerate(a):arr[i+1]+=c*Q(2*k+n-2,k+n-2)
    for i,c in enumerate(b):arr[i]-=c*Q(k,k+n-2)
    return tuple(arr)


def linear(n,l,k):
    p=[Q(0)]*(l+k+1);out={}
    for i,a in enumerate(zonal(n,l)):
        for j,b in enumerate(zonal(n,k)):p[i+j]+=a*b
    for h in range(len(p)-1,-1,-1):
        c=p[h]/zonal(n,h)[-1]
        if c:out[h]=c
        for i,a in enumerate(zonal(n,h)):p[i]-=a*c
    assert not any(p) and all(w>=0 for w in out.values()) and sum(out.values())==1
    return out


def expectation(n,J,obs):
    expn={():Q(1)}
    for e,l in obs:
        new=Counter()
        for t,w in expn.items():
            for i,c in enumerate(zonal(n,l)):
                if c:new[ind.norm(t+(e,)*i)]+=w*c
        expn=new
    val=Q(0)
    for t,w in expn.items():
        lo,hi=ind.integral(n,J,t,deg);val+=w*(lo+hi)/2
    err=3*sum(j for _,j in J)**(deg+1)/factorial(deg+1)
    # On the sphere the absolute value of every normalized harmonic is <=1.
    return ind.div((val-err,val+err),ind.integral(n,J,(),deg))


@lru_cache(None)
def one(n,j,l):
    if l==0:return (Q(1),Q(1))
    return expectation(n,[((0,1),j)],[((0,1),l)])


def product(items):
    cur=(Q(1),Q(1))
    for a in items:cur=ind.mult(cur,a)
    return cur


def audit(name,n,J,paths,cycle=False):
    # paths are (vertices in order, degree, color); factor blocks are obtained
    # by comparing edge sets, independently of any recursive leaf algorithm.
    polys=[((v[0],v[-1]),l) for v,l,_ in paths]
    union={}
    for i,(vertices,l,color) in enumerate(paths):
        for v,w in zip(vertices,vertices[1:]):union.setdefault(tuple(sorted((v,w))),[]).append(i)
    coupling=dict(J);by={}
    for e,idx in union.items():by.setdefault(tuple(idx),[]).append(e)
    fac=[]
    for idx,edges in by.items():
        a=paths[idx[0]][1]
        if len(idx)==1:fac.extend(one(n,coupling[e],a) for e in edges);continue
        k=paths[idx[1]][1];lo=hi=Q(0)
        for h,w in linear(n,a,k).items():
            u,v=product(one(n,coupling[e],h) for e in edges);lo+=w*u;hi+=w*v
        fac.append((lo,hi))
    theory=product(fac);actual=expectation(n,J,polys)
    diff=ind.minus(actual,theory)
    ef=expectation(n,J,[p for p,k in zip(polys,paths) if k[2]==0])
    eg=expectation(n,J,[p for p,k in zip(polys,paths) if k[2]==1])
    cov=ind.minus(actual,ind.mult(ef,eg))
    assert cov[0]>0
    if cycle:assert diff[0]>0
    else:assert diff[0]<=0<=diff[1]
    print(name,'joint',[float(v) for v in actual],'forest_product',[float(v) for v in theory],
          'covariance',[float(v) for v in cov],flush=True)
    return actual,theory


if __name__=='__main__':
    chain=[((0,1),Q(0)),((1,2),Q(0))]
    act,theory=audit('zero-J degree-three forest',4,chain,[([0,1],3,0),([1,2],3,0),([0,1,2],3,1)])
    assert act==theory==(Q(1,256),Q(1,256))
    long=[((i,i+1),j) for i,j in enumerate(map(Q,['1/8','1/7','1/6','1/5']))]
    audit('heterogeneous split-interval forest',3,long,[([0,1,2],2,0),([2,3,4],2,0),([1,2,3,4],2,1)])
    unequal=[((0,1),Q(1,3)),((1,2),Q(2,5))]
    audit('different degrees on one shared segment',3,unequal,[([0,1,2],1,0),([2,1,0],2,1)])
    audit('circle harmonics of degrees two and three',2,unequal,[([0,1,2],2,0),([2,1,0],3,1)])
    star=[((0,i),Q(0)) for i in range(1,5)]
    act,theory=audit('four-cycle failure of factorization',5,star,
        [([1,0,2],1,0),([3,0,4],1,0),([1,0,3],1,1),([2,0,4],1,1)],True)
    assert act==(Q(1,125),)*2 and theory==(Q(1,625),)*2
