"""Exact six-gluon MHV identity, with the number of colours left polynomial.

SPDX-License-Identifier: Apache-2.0
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations
import hashlib
import json


legs = (1, 2, 3, 4, 5, 6)
orders = [(1, *p, 6) for p in permutations((2, 3, 4, 5))]
paths = [p for p in permutations(legs[:-1]) if p[0] < p[-1]]
zero = (0, 0, 0)
unit = [{tuple(int(i == j) for i in range(3)): 1} for j in range(3)]
points = [{}, *unit, {zero: 1}]


def product(a, b):
    out = Counter()
    for u,x in a.items():
        for v,y in b.items():
            out[tuple(i+j for i,j in zip(u,v))] += x*y
    return {k:v for k,v in out.items() if v}


def numerator(path):
    """Multiply an oriented path amplitude by the common Vandermonde."""
    edges = list(zip(path, path[1:]))
    used = {tuple(sorted(pair)) for pair in edges}
    out = {zero: (-1)**sum(i>j for i,j in edges)}
    for i,j in combinations(legs[:-1], 2):
        if (i,j) in used:
            continue
        d = Counter(points[j-1])
        d.subtract(points[i-1])
        out = product(out, d)
    return out


@cache
def trace_expansion(word):
    expanded = {(word[0],): 1}
    for a in word[1:-1]:
        out = {}
        for w,c in expanded.items():
            out[w+(a,)] = c
            out[(a,)+w] = -c
        expanded = out
    return {w+(word[-1],):c for w,c in expanded.items()}


def loop_count(a,b):
    forward = dict(zip(a,a[1:]+a[:1]))
    backward = dict(zip(b,b[-1:]+b[:-1]))
    unseen = set(legs)
    count = 0
    while unseen:
        i = next(iter(unseen))
        count += 1
        while i in unseen:
            unseen.remove(i)
            i = forward[backward[i]]
    return count


@cache
def colour_polynomial(relative):
    terms = Counter()
    for left,c in trace_expansion(orders[0]).items():
        for right,e in trace_expansion(relative).items():
            terms[loop_count(left,right)] += c*e
    return terms


def add_outer(matrix, a, b, scale):
    for i,x in a.items():
        for j,y in b.items():
            matrix[i+j] += scale*x*y


def determinant_square():
    powers = [(1,0),(2,0),(0,1),(1,1)]
    det = {}
    for perm in permutations(range(4)):
        terms = [powers[i] for i in perm[:3]]
        mon = tuple(a for a,b in terms)+tuple(b for a,b in terms)
        det[mon] = (-1)**sum(i>j for n,i in enumerate(perm) for j in perm[n+1:])
    conjugate = {m[3:]+m[:3]:v for m,v in det.items()}
    return product(det,conjugate)


def main():
    ddm = [numerator(w[:-1]) for w in orders]
    leading = Counter()
    for p in paths:
        f = numerator(p)
        add_outer(leading,f,f,1)
    full = [Counter() for k in range(7)]
    for a,v in zip(orders,ddm):
        relabel = dict(zip(a,legs))
        for b,w in zip(orders,ddm):
            rel = tuple(relabel[i] for i in b)
            for power,coeff in colour_polynomial(rel).items():
                if coeff:
                    add_outer(full[power],v,w,coeff)
    square = determinant_square()
    # 2*N^4*(N^2-1) leading and 24*N^2*(N^2-1) determinant.
    for k,polynomial in enumerate(full):
        lc = {6:2,4:-2}.get(k,0)
        sc = {4:24,2:-24}.get(k,0)
        for mon in set(polynomial)|set(leading)|set(square):
            assert polynomial[mon] == lc*leading[mon]+sc*square.get(mon,0), (k,mon)
    digest = json.dumps(sorted((m,1728*c) for m,c in square.items()),separators=(",",":"))
    result = {"colour_ranks":"polynomial identity in N, coefficients of N^0 through N^6",
              "DDM_basis":len(ddm),"undirected_cycles":len(paths),
              "SU3_leading_cycle_coefficient":1296,"SU3_determinant_coefficient":1728,
              "nonzero_determinant_square_coefficients":len(square),
              "SU3_polynomial_sha256":hashlib.sha256(digest.encode("ascii")).hexdigest()}
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
