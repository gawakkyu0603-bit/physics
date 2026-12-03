"""Exact positive-orthant certificate for the quotient of two isotropic pairs."""
from math import comb
import sympy as S
x,y,lam=S.symbols("x y L")
def homogeneous(f):
    P=S.Poly(f,x,y)
    nx,ny=P.degree(x),P.degree(y)
    a=[[0]*(ny+1) for _ in range(nx+1)]
    # x=u/(1+u), y=v/(1+v); remove the positive denominators
    for (i,j),c in P.terms():
        for s in range(i,nx+1):
            for t in range(j,ny+1):
                a[s][t]+=int(c)*comb(nx-i,s-i)*comb(ny-j,t-j)
    return a

def check_factor(factor):
    values=[v for row in homogeneous(factor) for v in row]
    assert min(values)>=0 and max(values)>0 or max(values)<=0 and min(values)<0

def certify(p,q):
    factors=S.factor_list(S.resultant(p,q,lam))[1]
    small={f:m for f,m in factors if S.degree(f,x)<32}
    assert small=={y+1:1,y:2,x:6,x-1:4,x+1:4,x**2+y:1,x**2*y+1:1}, small
    for f in small:
        check_factor(f)
    (F,m),=[(f,m) for f,m in factors if S.degree(f,x)>=32]
    assert m==1 and S.degree(F,x)==32 and S.degree(F,y)==14
    nums=[v for row in homogeneous(F) for v in row]
    assert len(nums)==495 and sum(v>0 for v in nums)==467 and nums.count(0)==28
    assert min(nums)==0 and max(nums)==3374138455351296
    print("Seven explicit low-degree factors, all nonvanishing on the open square.")
    print("Residual bidegree (32,14): 467 positive coefficients, 28 zeros; maximum =",max(nums))
