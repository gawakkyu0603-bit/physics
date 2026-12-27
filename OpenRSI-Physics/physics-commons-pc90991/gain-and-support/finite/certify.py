"""Certified finite-degree lower and upper bounds using reversed moments.

Run with Python and python-flint. No NumPy is required for this file.
"""
from flint import arb as A, arb_poly as P, ctx
from math import comb
import json
import sys
import time


def require(test):
    if not test:
        raise ArithmeticError("certificate failed")


def moments(n, nodes, weights):
    """M[j] is the moment of s^j, j=0,...,n."""
    M = [A(0) for _ in range(n+1)]
    for s,w in zip(nodes, weights):
        t=w
        for j in range(n+1):
            M[j] += t
            t *= s
    return M


def residual(n, M):
    """R(s) with the exact minimizing modal polynomials for the supplied law."""
    row=P(M[n-1::-1])
    old=P()
    poly,prev=P([1]),P()
    result=P()
    for k in range(n//2+1):
        lead=poly[k]
        require(0 not in lead)
        factor=A(comb(n,k))/lead
        f=poly*factor
        result=result.left_shift(2)+(f*f)*(1 if 2*k==n else 2)
        if k==n//2:
            break
        require(row[0]>0)
        alpha=row[1]/row[0]-(old[1]/old[0] if k else A(0))
        beta=row[0]/old[0] if k else A(0)
        nxt=(row.right_shift(2)-row.right_shift(1)*alpha-old.right_shift(2)*beta)
        old,row=row,nxt.truncate(n-2*k-2)
        prev,poly=poly,poly-poly.left_shift(1)*alpha-prev.left_shift(2)*beta
    return result.left_shift(n%2)


def bound(record, prec=None):
    n=record["n"]
    ctx.prec=prec if prec is not None else 14*n+240
    scale=record["scale"]
    s,w=record["s"],record["w"]
    require(n>=2 and len(s)==len(w)==n//2+1 and all(isinstance(i,int) for i in s+w))
    require(isinstance(scale,int) and scale>0 and s[-1]==scale and min(s)>=0)
    require(all(x<y for x,y in zip(s,s[1:])) and (s[0]==0)==(n%2==0))
    require(min(w)>0 and sum(w)==scale)
    x=[A(i)/scale for i in s]
    y=[A(i)/scale for i in w]
    M=moments(n,x,y)
    R=residual(n,M)
    attained=sum(R[k]*M[k] for k in range(n+1))
    roots=x[:-1]+x[1-n%2:-1]
    G=P.from_roots(roots+[A(1)])*(-comb(2*n,n))
    H=R+G
    # Fourier coefficients of H((2+z+1/z)/4), shifted by n.
    coeff=P([H[n]])
    for j in range(n-1,-1,-1):
        coeff=(coeff+coeff.left_shift(1)*2+coeff.left_shift(2))*A("0.25")
        coeff[n-j] = coeff[n-j]+H[j]
    upper=coeff[n]+2*sum(abs(coeff[k]) for k in range(n))
    return n*(attained-2),n*(upper-2)


if __name__=="__main__":
    for filename in sys.argv[1:]:
        for item in json.load(open(filename,encoding="utf8")):
            tic=time.perf_counter()
            low,high=bound(item)
            print(item["n"],low.str(16),high.str(16),"seconds", round(time.perf_counter()-tic,3),flush=True)
