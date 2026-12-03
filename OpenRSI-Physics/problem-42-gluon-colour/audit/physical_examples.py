"""Exact real momentum examples for the six-leg MHV formula, in SymPy."""
from itertools import combinations, permutations
from pathlib import Path
import json
from sympy import Matrix, I, Rational, conjugate, prod, simplify, zeros
from trace_check import coefficient, commutator_trace


def norm(z):
    return simplify(z * conjugate(z))


def vector(rows):
    return [Matrix(r) for r in rows]


def test(label, legs, colors, orderings, physical):
    herm = [v * v.H for v in legs]
    signs = [-1,-1,1,1,1,1]
    momenta = [s * v for s,v in zip(signs,herm)]
    conservation = sum(momenta, zeros(2)).applyfunc(simplify) == zeros(2)
    assert conservation == physical
    bracket = {(i,j): Matrix.hstack(legs[i],legs[j]).det()
               for i in range(6) for j in range(6)}
    vandermonde = prod(bracket[i,j] for i,j in combinations(range(6),2))
    assert vandermonde != 0
    rows = [[a * b for a in (u*u, u*v, v*v) for b in (conjugate(u),conjugate(v))]
            for u,v in legs]
    det = Matrix(rows).det()
    def reciprocal(w):
        return simplify(1 / prod(bracket[a,b] for a,b in zip(w,w[1:]+w[:1])))
    cycles = [(0,)+w for w in permutations(range(1,6)) if w[0]<w[-1]]
    leading = simplify(1296 * sum(norm(reciprocal(w)) for w in cycles))
    ddm = Matrix([reciprocal((0,)+w+(5,)) for w in orderings])
    full = simplify((ddm.H * colors * ddm)[0])
    correction = simplify(1728 * norm(det) / norm(vandermonde))
    assert simplify(full-leading-correction)==0
    triples = [simplify(sum((momenta[i] for i in ids),zeros(2)).det())
               for ids in combinations(range(6),3)]
    spatial = Matrix([[simplify(a[0,1]+a[1,0]), simplify((a[1,0]-a[0,1])/I),
                       simplify(a[0,0]-a[1,1])] for a in herm])
    return {'name':label, 'legs':[[str(x) for x in v] for v in legs],
            'momentum_conserved':conservation,'minimum_absolute_triple_mass_squared':str(min(abs(x) for x in triples)),
            'rank_spatial_momenta':spatial.rank(), 'squared_determinant':str(norm(det)),
            'squared_vandermonde':str(norm(vandermonde)), 'stripped_DDM_SU3':str(full),
            'stripped_adjdim_leading_SU3':str(leading), 'stripped_correction':str(correction)}


def main():
    ordered=list(permutations(range(1,5)))
    ws=[commutator_trace(w) for w in ordered]
    gram=Matrix([[sum(v*3**k for v,k in zip(coefficient(a,b),(2,4,6))) for b in ws] for a in ws])
    octahedron=vector([(2,0),(0,2),(1,1),(1,-1),(1,I),(1,-I)])
    plane=vector([(5,0),(0,5),(1,2),(-2,1),(4,2),(-2,4)])
    sl2=Matrix([[1,0],[I/2,1]])
    assert sl2.det()==1
    examples=[test('physical strict',octahedron,gram,ordered,True),
              test('physical planar',plane,gram,ordered,True),
              test('physical planar after a nonunitary SL2 map',[sl2*v for v in plane],gram,ordered,True),
              test('five on a circle and one outside',vector([(1,0),(0,1),(1,1),(1,-1),(1,2),(1,I)]),gram,ordered,False)]
    assert Rational(examples[0]['stripped_correction'])>0
    assert [v['stripped_correction'] for v in examples[1:]]==['0']*3
    assert [v['rank_spatial_momenta'] for v in examples[:3]]==[3,2,3]
    assert examples[1]['stripped_DDM_SU3']==examples[2]['stripped_DDM_SU3']
    assert all(Rational(v['minimum_absolute_triple_mass_squared'])>0 for v in examples[:3])
    path=Path(__file__).with_name('physical-examples.json')
    path.write_text(json.dumps(examples,indent=2)+'\n',encoding='utf8')
    print([(x['name'],x['stripped_correction']) for x in examples])


if __name__=='__main__':main()
