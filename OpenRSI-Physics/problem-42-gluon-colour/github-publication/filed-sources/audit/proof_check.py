"""Prove the cleared six-point MPX identity in a polynomial ring over Z."""
from itertools import combinations, permutations
from math import prod
import sympy as sp


def main():
    X=sp.symbols('x y z X Y Z'); hol=X[:3];anti=X[3:]
    V=range(6);edges=set(combinations(V,2))
    h=(0,1,*hol,None);a=(0,1,*anti,None)
    def spin(z,i):return (0,1) if z[i] is None else (1,z[i])
    def bracket(z,i,j):
        p,q=spin(z,i),spin(z,j)
        return p[0]*q[1]-p[1]*q[0]
    def invsig(sequence):
        return (-1)**sum(x>y for i,x in enumerate(sequence) for y in sequence[i+1:])
    def oriented(w):
        links=tuple(zip(w,w[1:]+w[:1]))
        return frozenset(tuple(sorted(e)) for e in links),(-1)**sum(i>j for i,j in links)
    cycles={}
    for p in permutations(range(1,6)):
        if p[0]>p[-1]:continue
        keys,sgn=oriented((0,)+p)
        numerator=sgn*prod(bracket(h,*e) for e in edges-keys)
        cycles[keys]=sgn,sp.Poly(numerator,*hol,domain=sp.ZZ).as_dict()
    # Real and imaginary spinors are algebraically independent after complexification.
    coeff={}; counts={}; pairs=0
    for (C,(s0,u)),(D,(s1,v)) in combinations(cycles.items(),2):
        if C&D:continue
        M=tuple(sorted(edges-C-D));pf=invsig(sum((tuple(e) for e in M),()))
        assert s0*s1==pf
        counts[M]=counts.get(M,0)+1;pairs+=1
        for l,c in u.items():
            for r,d in v.items():
                for key in (l+r,r+l):coeff[key]=coeff.get(key,0)+c*d
    assert pairs==90 and len(counts)==15 and set(counts.values())=={6}
    P=sp.Poly.from_dict({k:v for k,v in coeff.items() if v},X,domain=sp.ZZ)
    row=[]
    for i in V:
        s,t=spin(h,i);u,v=spin(a,i)
        row.append([s*s*u,s*t*u,t*t*u,s*s*v,s*t*v,t*t*v])
    # Laplace/Leibniz gives the actual determinant without rational-function division.
    F=sp.Poly(sum(invsig(p)*prod(row[j][p[j]] for j in V) for p in permutations(V)),*X,domain=sp.ZZ)
    conj=sp.Poly.from_dict({m[3:]+m[:3]:v for m,v in F.terms()},X,domain=sp.ZZ)
    assert P==6*F*conj
    print('S6 Pfaffian orbit signs checked for all 90 unordered pairs in 15 six-element fibres.')
    print('Polynomial ring Z[x,y,z,X,Y,Z]. Ordered disjoint-pair sum = 6 det(2,1) det(1,2).')
    print('Terms of Segre determinant and cleared ordered interference:',len(F.terms()),len(P.terms()))


if __name__=='__main__':main()
