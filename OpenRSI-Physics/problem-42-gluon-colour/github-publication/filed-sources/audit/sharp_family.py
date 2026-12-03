"""Verify the normal quartic coefficient by enumerating six-point MHV cycles."""
from itertools import combinations,permutations
from math import prod
import sympy as s


def main():
    z,w,r,E=s.symbols('z w r E',real=True)
    pts=(0,1,-1,z,-z,None);V=range(6);edges=set(combinations(V,2))
    def spin(i):return (0,1) if pts[i] is None else (1,pts[i])
    def d(a,b):
        a0,a1=spin(a);b0,b1=spin(b);return a0*b1-a1*b0
    delta=s.factor(prod(d(i,j) for i,j in edges))
    def degree_pair(p):
        el=tuple(zip(p,p[1:]+p[:1]))
        C=frozenset(tuple(sorted(e)) for e in el);sgn=(-1)**sum(a>b for a,b in el)
        n=s.Poly(sgn*prod(d(i,j) for i,j in edges-C),z)
        return C,n
    C=dict(degree_pair((0,)+p) for p in permutations(range(1,6)) if p[0]<p[-1])
    def tensor(p,q):return s.Poly.from_dict({(i,j):a*b for (i,),a in p.terms() for (j,),b in q.terms()},(z,w))
    L=1296*sum(tensor(p,p) for p in C.values())
    correction=288*sum(tensor(p,q)+tensor(q,p) for (a,p),(b,q) in combinations(C.items(),2) if not a&b)
    cs=s.factor(correction.as_expr());ll=s.factor(L.as_expr().subs({z:r,w:r}))
    K=s.factor(27648*16*r*r/ll)
    assert s.expand(cs-27648*z*w*(z-w)**4)==0
    assert s.expand(delta**2-16*z**6*(z*z-1)**4)==0
    assert s.factor(K.subs(r,2))>0
    print('Dhol =',delta)
    print('Cleared SU(3) correction =',cs)
    print('Cleared SU(3) leading at real r =',ll)
    print('Relative correction / epsilon^4 at epsilon -> 0 =',K)
    print('r=2 exact positive relative quartic coefficient =',K.subs(r,2))
    subs={z:s.I,w:-s.I}
    assert s.simplify(cs.subs(subs)/L.as_expr().subs(subs))==s.Rational(1,6)


if __name__=='__main__':main()
