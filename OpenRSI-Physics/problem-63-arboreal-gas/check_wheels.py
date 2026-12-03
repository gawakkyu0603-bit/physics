"""Exact direct enumeration and independent transfer comparisons for weighted wheels."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
import json
from pathlib import Path
from random import Random


def mm(A, B):
    a,b,c,d=A; e,f,g,h=B
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h


def transfer(x, t, extra):
    M=(1,0,0,1)
    for u,v in zip(x,t):
        M=mm(M,(1+v+u*v,u,v,1))
    return M[0]+M[3]-2+extra


def formula(x,t,extra,i,j):
    if i%2 and not j%2: return formula(x,t,extra,j,i)
    matrices=[]
    for u,v in zip(x,t):
        matrices.extend(((1,u,0,1),(1+v,0,v,1)))
    def arc(i,j):
        m=(1,0,0,1)
        k=(i+1)%len(matrices)
        while k!=j:
            m=mm(m,matrices[k]);k=(k+1)%len(matrices)
        return m,m[0]*m[3]-m[1]*m[2]
    A,DA=arc(i,j);B,DB=arc(j,i)
    correction=2-extra
    if i%2==j%2==0:
        c,g=A[2],B[2]
        envelope=(DA-1)**2*DB+(DB-1)**2*DA+correction*(DA-1)*(DB-1)
        return c*c*DB+g*g*DA+correction*c*g,envelope
    if i%2==j%2==1:
        P=(1,0,1,-1)
        a,b,c,d=mm(P,mm(A,P));e,f,g,h=mm(P,mm(B,P))
        return correction*a*e-DA*DB-DA*f*g-DB*b*c,(1-extra)*DA*DB
    a,b,c,d=A;e,f,g,h=B
    value=DA*e*(e-g)+DB*d*(c+d)-correction*e*(c+d)
    return value,extra*DA*DB


def exact_forests(x,y):
    n=len(x); edges=[]
    for i in range(n):
        edges.extend(((n,i),(i,(i+1)%n)))
    weights=[w for pair in zip(x,y) for w in pair]
    # Common denominator of all edge monomials.
    den=prod(w.denominator for w in weights)
    nums=[w.numerator for w in weights]; dens=[w.denominator for w in weights]
    totals=[0]*(2*n); pairs={(i,j):0 for i,j in combinations(range(2*n),2)}
    partition=0
    def visit(k, roots, chosen, weight):
        nonlocal partition
        if k==2*n:
            partition+=weight
            for i in chosen: totals[i]+=weight
            for i,j in combinations(chosen,2):pairs[i,j]+=weight
            return
        visit(k+1,roots,chosen,weight*dens[k])
        u,v=edges[k]; a,b=roots[u],roots[v]
        if a!=b:
            new_roots=tuple(a if r==b else r for r in roots)
            visit(k+1,new_roots,chosen+(k,),weight*nums[k])
    visit(0,tuple(range(n+1)),(),1)
    return Q(partition,den),[Q(v,den) for v in totals],{k:Q(v,den) for k,v in pairs.items()}


def covariance_delta(x,y,extra,i,j):
    t=[1/v for v in y]
    def eval_at(s,w):
        X,T=x.copy(),t.copy()
        (X if i%2==0 else T)[i//2]=s
        (X if j%2==0 else T)[j//2]=w
        return transfer(X,T,extra)
    p00,p01,p10,p11=(eval_at(a,b) for a,b in ((0,0),(0,1),(1,0),(1,1)))
    delta=p01*p10-p00*p11
    signed=delta if i%2==j%2 else -delta
    value,envelope=formula(x,t,extra,i,j)
    assert value==signed
    zero_value,zero_envelope=formula([0]*len(t),t,extra,i,j)
    assert zero_envelope==envelope and zero_value==envelope
    if extra<=1: assert signed>=envelope
    wi=x[i//2] if i%2==0 else t[i//2]
    wj=x[j//2] if j%2==0 else t[j//2]
    sign=-1 if i%2==j%2 else 1
    return sign*wi*wj*delta/transfer(x,t,extra)**2


def check(n,extra,x,y,data):
    Z, marg, joint=data
    bonus=extra*prod(y)
    Z+=bonus
    t=[1/v for v in y]
    assert transfer(x,t,extra)*prod(y)==Z
    for (i,j),joint_sum in joint.items():
        mi=marg[i]+int(i%2==1)*bonus
        mj=marg[j]+int(j%2==1)*bonus
        both=joint_sum+int(i%2==j%2==1)*bonus
        covariance=(both*Z-mi*mj)/Z**2
        assert covariance==covariance_delta(x,y,extra,i,j)
        if extra<=1: assert covariance<0
    return len(joint)


def main():
    if not __debug__: raise RuntimeError("Run Python without -O.")
    rng=Random(6303); examples=[]; pairs=0
    for n in range(3,8):
        for trial in range(2):
            x=[Q(rng.randrange(1,12),rng.randrange(1,10)) for i in range(n)]
            y=[Q(rng.randrange(1,12),rng.randrange(1,10)) for i in range(n)]
            data=exact_forests(x,y)
            for extra in [Q(0),Q(1,3),Q(1)]:
                pairs+=check(n,extra,x,y,data)
    for n in [3,4,5,6,7]:
        x=[Q(1,1000)]*n;y=[Q(1)]*n;extra=Q(2)
        data=exact_forests(x,y)
        pairs+=check(n,extra,x,y,data)
        v=covariance_delta(x,y,extra,1,3)
        assert v>0
        examples.append({"n":n,"extra":str(extra),"spoke":str(x[0]),"rim":"1","covariance_rim_0_1":str(v)})
    report={"all_exact_pair_checks":pairs,"mixture_levels":["0","1/3","1"],"counterexamples_outside_range":examples}
    path=Path(__file__).with_name("wheel-verification.json")
    path.write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    print("direct enumerations, transfer covariances, arc formulas and zero-spoke envelopes agree:",pairs,"pairs;",len(examples),"positive witnesses for lambda=2")


if __name__=="__main__":main()
