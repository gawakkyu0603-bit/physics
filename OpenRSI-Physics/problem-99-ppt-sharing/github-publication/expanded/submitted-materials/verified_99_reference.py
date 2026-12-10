"""Independent exact certificate checker. No archived input data are embedded."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from math import prod
from pathlib import Path


def bareiss(rows):
    a = [list(row) for row in rows]
    prev = sign = 1
    for j in range(len(a)-1):
        if not a[j][j]:
            k = next((k for k in range(j+1, len(a)) if a[k][j]), None)
            if k is None:
                return 0
            a[j], a[k] = a[k], a[j]
            sign = -sign
        pivot = a[j][j]
        for row in a[j+1:]:
            coef = row[j]
            for l in range(j+1,len(a)):
                row[l] = (pivot*row[l]-coef*a[j][l])//prev
        prev = pivot
    return sign*a[-1][-1]


def rounded_bounds(rows, scale, all_sizes):
    """Lower bounds for least eigenvalues on every allowed subset size, using Cauchy-Binet."""
    n, d = len(rows), len(rows[0])
    den = 2**32
    integer_rows = [[(1 if x>=0 else -1)*(abs(x)*den//scale) for x in row] for row in rows]
    assert all(sum(x*x for x in row)<=scale**2 for row in rows)
    minors = [0]*(1<<n)
    for ix in combinations(range(n),d):
        minors[sum(1<<i for i in ix)]=bareiss([integer_rows[i] for i in ix])**2
    if all_sizes:
        # The subset zeta transform sums all d-row minor squares inside each larger set.
        for j in range(n):
            width = 1<<j
            for block in range(0,len(minors),2*width):
                for dest in range(block+width,block+2*width):
                    minors[dest] += minors[dest-width]
    minima = {}
    for mask,value in enumerate(minors):
        k=mask.bit_count()
        if k>=d and (all_sizes or k==d):
            minima[k]=min(value,minima.get(k,value))
    result={}
    for k,det_min in sorted(minima.items()):
        # The truncated row norms are <=1, so trace of the Gram matrix <=k.
        gram_bound = Fraction(det_min,den**(2*d))*Fraction(d-1,k)**(d-1)
        # Frobenius perturbation of the rectangular row matrix <=sqrt(k*d)/den.
        assert 4*k*d < gram_bound*den**2
        result[k]=gram_bound/4
    return result


def real_entry(lower,i,j):
    value=lower[max(i,j)][min(i,j)]
    if isinstance(value,list):
        assert value[1]==0
        return value[0]
    return value


def primal_overlap(doc):
    # Direct Choi contraction for a real input/output frame, including Choi trace normalization.
    d=doc["dimension"]
    cert=doc["nonseparability"]
    c1,c2=(doc[k]["lower"] for k in ("first","second"))
    denom=doc["first"]["scale"]*doc["second"]["scale"]*cert["scale"]**4*d
    overlap=0
    for a,b in zip(cert["left"],cert["right"]):
        for j in range(d):
            for k in range(d):
                first=sum(a[i]*a[l]*real_entry(c1,i*d+j,l*d+k) for i in range(d) for l in range(d))
                second=sum(b[u]*b[v]*real_entry(c2,j*d+u,k*d+v) for u in range(d) for v in range(d))
                overlap += first*second
    return Fraction(overlap,denom)


def verify(path):
    doc=json.loads(path.read_text(encoding="utf-8"))
    cert=doc["nonseparability"]
    d=doc["dimension"]
    left,right=cert["left"],cert["right"]
    n=len(right)
    assert len(left)==n==2*d-1 and all(len(row)==d for row in left+right)
    assert not ("input" in cert or "output" in cert)
    overlap=primal_overlap(doc)
    alpha=rounded_bounds(left,cert["scale"],False)[d]
    betas=rounded_bounds(right,cert["scale"],True)
    # gamma <= n and all proper independent prefixes contain exactly their selected rays.
    threshold=alpha*prod(betas.values())/d/n**(d-1)
    assert 0 < overlap < Fraction(1,10**102)
    assert threshold > Fraction(1,10**85)
    assert overlap<threshold
    print("Exact: 0 < normalized frame overlap < 10^-102 < 10^-85 < finite-copy threshold.")
    print("Endpoint:",d,"equal output systems; reduced signed slack exceeds 10^-85 - 10^-102.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate",type=Path)
    verify(parser.parse_args().certificate)
