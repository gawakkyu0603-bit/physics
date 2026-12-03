# SPDX-License-Identifier: Apache-2.0
"""Check the whole PC-322 theorem from the frozen certificates using only Python's standard library."""
import json
from fractions import Fraction
from itertools import combinations,permutations,product
from math import gcd
from pathlib import Path
from validate_certificate import verify

BASE=Path(__file__).resolve().parent


def ray(v):
    g=gcd(*v)
    w=tuple(i//g for i in v)
    return w if next(x for x in w if x)>0 else tuple(-x for x in w)


def ip(a,b):
    return sum(x*y for x,y in zip(a,b))


def normal(p,q):
    return ray((p[1]*q[2]-p[2]*q[1],p[2]*q[0]-p[0]*q[2],p[0]*q[1]-p[1]*q[0]))


def ray_graph(rays):
    edges={(i,j) for i,j in combinations(range(len(rays)),2) if ip(rays[i],rays[j])==0}
    triads={t for t in combinations(range(len(rays)),3) if all(x in edges for x in combinations(t,2))}
    return edges,triads


def coloring(rays, removed=None):
    pairs,triads=ray_graph(rays)
    clauses=[tuple(-(j+1) for j in p) for p in pairs if removed not in p]
    clauses.extend(tuple(j+1 for j in t) for t in triads if removed not in t)
    def visit(rows,ones):
        if not rows:return ones
        clause=min(rows,key=len)
        for lit in clause:
            next_rows=[tuple(j for j in row if j!=-lit) for row in rows if lit not in row]
            answer=visit(next_rows,ones|({lit} if lit>0 else set()))
            if answer is not None:return answer
        return None
    ones=visit(clauses,set())
    if ones is not None:
        assert all(any((x>0)==(abs(x) in ones) for x in row) for row in clauses)
    return ones


def main():
    base={ray(v) for v in product(range(-2,3),repeat=3) if v!=(0,0,0)}
    ext={normal(p,q) for p,q in combinations(base,2)}-base
    neigh={v:{p for p in base if ip(p,v)==0} for v in ext}
    innertri={v:any(ip(a,b)==0 for a,b in combinations(neigh[v],2)) for v in ext}
    norm=lambda v:tuple(sorted(map(abs,v)))
    assert len(base)==49 and len(ext)==300
    assert not any(len(neigh[v])>=3 and innertri[v] for v in ext)
    pairs=set()
    for a,b in combinations(ext,2):
        edge=ip(a,b)==0
        if all(len(neigh[v])+int(edge)>=3 and (innertri[v] or (edge and neigh[a]&neigh[b])) for v in (a,b)):
            pairs.add(frozenset((a,b)))
    record=json.loads((BASE/"irreducible-33.json").read_bytes())
    pool=[tuple(v) for v in record["rays"]]
    a,b=pool[-2:]
    assert set(pool[:-2])==base and len(pool)==51
    assert (a,b)==((1,-3,-2),(4,2,-1))
    assert record["bound"]==33 and record["forced"]==[50,51] and record["base_colorable"] is True
    equivalent=set()
    for perm in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            f=lambda q:ray(tuple(q[i]*s for i,s in zip(perm,signs)))
            equivalent.add(frozenset((f(a),f(b))))
    assert pairs==equivalent and len(pairs)==24
    print("Exactly zero one-outsider and 24 two-outsider candidates; one signed-permutation orbit.")
    verify(BASE/"irreducible-33.json")
    regular=json.loads((BASE/"pair-30.json").read_bytes())
    assert [tuple(v) for v in regular["rays"]]==pool and regular["bound"]==30 and regular["forced"]==[] and not regular.get("base_colorable",False)
    verify(BASE/"pair-30.json")
    payload=json.loads((BASE/"rays.json").read_bytes())
    witness=[tuple(v) for v in payload["rays"]]
    assert len(witness)==len(set(witness))==34 and set(witness)<=set(pool) and set(witness)-base=={a,b}
    assert coloring(witness) is None
    witnesses=[coloring(witness,removed=i) for i in range(len(witness))]
    assert all(w is not None for w in witnesses)
    p,t=ray_graph(witness)
    assert (len(p),len(t))==(80,19)
    overlap=lambda u,v:Fraction(ip(u,v)**2,ip(u,u)*ip(v,v))
    all_inner={overlap(x,y) for x,y in combinations(base,2)}
    ref=(1,0,0)
    assert ref in witness and overlap(a,ref)==Fraction(1,14) and Fraction(1,14) not in all_inner
    assert all(x.denominator%7 for x in all_inner)
    print("34 distinct rays, 80 orthogonal pairs, 19 triples, 34 successful deletion colorings.")
    print("Squared overlap 1/14 rules out every common orthogonal or unitary embedding in the height-two pool.")
if __name__=="__main__":
    main()

