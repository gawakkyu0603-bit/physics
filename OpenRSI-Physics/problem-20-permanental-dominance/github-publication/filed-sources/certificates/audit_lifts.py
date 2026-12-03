"""Independent exact verification of positively lifted rank-two Gram inequalities.

No imports from the generating solver, optimization libraries or official checker.
For variable i the implicit complementary degree is 2*d_i minus the sine exponent.
"""
from collections import Counter
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations, product
import json
from math import comb, prod
from pathlib import Path


HERE=Path(__file__).resolve().parent
DATA=HERE.parent
CASES=("C5","D5+","F20_2")
ZERO=(0,0,0,0)


def subgroup(case):
    coefficients={}
    for slope,weight in {"C5":[(1,1)],"D5+":[(1,1),(-1,1)],
            "F20_2":[(1,1),(-1,1),(2,-1),(-2,-1)]}[case]:
        for offset in range(5):
            perm=tuple((slope*j+offset)%5 for j in range(5))
            coefficients[perm]=weight
    return coefficients


def physical(case):
    # Site 0 is (1,0). At each directed permutation edge choose either the
    # cosine or sine product. This enumerates homogeneous coefficients directly.
    out=Counter()
    chi=subgroup(case)
    for perm in permutations(range(5)):
        weight=1-chi.get(perm,0)
        if not weight:
            continue
        allowed=[(i-1,perm[i]-1) for i in range(1,5) if perm[i]]
        for mask in range(1<<len(allowed)):
            deg=[0]*4
            for k,(i,j) in enumerate(allowed):
                if mask&(1<<k):
                    deg[i]+=1
                    deg[j]+=1
            out[tuple(deg)]+=weight
    return out


def lift(poly,degrees):
    out=Counter()
    for extra in product(*(range(k) for k in degrees)):
        coef=prod(comb(d-1,h) for d,h in zip(degrees,extra))
        for e,v in poly.items():
            out[tuple(i+2*h for i,h in zip(e,extra))]+=coef*v
    return out


def pos(matrix):
    """Positive-semidefinite test by rational symmetric elimination in connected blocks."""
    n=len(matrix)
    assert n and all(len(row)==n for row in matrix)
    assert all(matrix[i][j]==matrix[j][i] for i,j in product(range(n),repeat=2))
    todo=set(range(n))
    ranks=[]
    while todo:
        start=min(todo); order=[start]; todo.remove(start)
        for i in order:
            neighbors=[j for j in todo if matrix[i][j]]
            todo.difference_update(neighbors)
            order.extend(neighbors)
        S=[[matrix[i][j] for j in order] for i in order]
        rank=0
        for i in range(len(S)):
            diag=S[i][i]
            if diag==0:
                assert all(S[j][i]==0 for j in range(i+1,len(S))),"zero pivot with nonzero off diagonal"
                continue
            assert diag>0,"negative rational pivot"
            rank+=1
            for j in range(i+1,len(S)):
                if not S[j][i]:
                    continue
                ratio=S[j][i]/diag
                for k in range(i+1,j+1):
                    S[j][k]-=ratio*S[k][i]
        ranks.append(rank)
    return sum(ranks)


def basis(degrees):
    return list(product(*(range(d+1) for d in degrees)))


def verify(path,original):
    raw=path.read_bytes()
    v=json.loads(raw)
    degrees=tuple(v["degrees"]); assert len(degrees)==4 and all(d>=1 for d in degrees)
    mon=basis(degrees)
    gram=[[Q(c) for c in row] for row in v["gram"]]
    assert len(gram)==len(mon)
    rank=pos(gram)
    rhs=Counter()
    for i,a in enumerate(mon):
        for j,b in enumerate(mon):
            rhs[tuple(u+v for u,v in zip(a,b))]+=gram[i][j]
    expected=lift(original,degrees)
    c=Q(v["margin"])
    for h in mon:
        expected[tuple(2*i for i in h)]-=c*prod(comb(d,i) for d,i in zip(degrees,h))
    assert dict((k,v) for k,v in expected.items() if v)==dict((k,v) for k,v in rhs.items() if v)
    return {"file":path.name,"sha256":sha256(raw).hexdigest(),"case":v["case"],"margin":str(c),
            "degrees":list(degrees),"basis_size":len(mon),"rank":rank,"coefficient_slots":len(rhs)}


def dual(path,physical):
    raw=path.read_bytes(); data=json.loads(raw)
    y={tuple(map(int,k.split(","))):Q(v) for k,v in data["moments"].items()}
    mon=basis((1,1,1,1))
    assert set(y)==set(product(range(3),repeat=4))
    H=[[y[tuple(i+j for i,j in zip(a,b))] for b in mon] for a in mon]
    rank=pos(H)
    num=sum(v*y[e] for e,v in physical.items())
    den=sum(y[tuple(2*i for i in a)] for a in mon)
    assert den>0 and num/den==Q(data["upper"])
    return {"file":path.name,"sha256":sha256(raw).hexdigest(),"case":data["case"],"rank":rank,
            "moment_count":len(y),"squarefree_upper":str(num/den)}


def upper_examples(path):
    raw = path.read_bytes()
    data = json.loads(raw)
    assert set(data) == set(CASES)
    results = {}
    for case, record in data.items():
        slopes = [Q(x) for x in record["slopes"]]
        assert len(slopes) == 5 and len(set(slopes)) > 1
        # Exact rational Gram without square roots. Its diagonal product
        # cancels all five column lengths in the normalized objective.
        gram = [[1 + x * y for y in slopes] for x in slopes]
        diagonal_product = prod(gram[i][i] for i in range(5))
        terms = {p: prod(gram[i][j] for i, j in enumerate(p))
                 for p in permutations(range(5))}
        permanent = sum(terms.values())
        group_terms = sum(w * terms[p] for p, w in subgroup(case).items())
        upper = (permanent - group_terms) / diagonal_product
        assert upper == Q(record["upper"]), "rational example and asserted upper differ"
        results[case] = str(upper)
    return sha256(raw).hexdigest(), results


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O so all exact verification assertions execute.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=DATA)
    parser.add_argument("--output", type=Path, default=HERE / "lift-audit.json")
    args = parser.parse_args()
    data = args.directory
    result={}
    examples_hash, sample = upper_examples(data / "upper-examples.json")
    for case in CASES:
        original=physical(case)
        prefix=case.replace("+","plus")
        r=dual(data/(prefix+"-ceiling.json"),original)
        best=verify(data/(prefix+"-lift012.json"),original)
        assert r["case"] == best["case"] == case and best["degrees"] == [2,2,2,1]
        difference=Q(best["margin"])-Q(r["squarefree_upper"])
        width=Q(sample[case])-Q(best["margin"])
        assert difference>0 and width>=0
        result[case]={"dual":r,"certificate":best,
                      "improvement_on_ceiling":str(difference),
                      "physical_upper":sample[case],"bracket_width":str(width),
                      "upper_examples_sha256":examples_hash}
        print(case, best["margin"], "rank", best["rank"], "dual rank",r["rank"],
              "ceiling",r["squarefree_upper"], "physical upper", sample[case])
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8",newline="\n")


if __name__=="__main__":
    main()
