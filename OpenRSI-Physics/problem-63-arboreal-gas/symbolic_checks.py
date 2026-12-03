"""Direct integer coefficient tests; no transfer-matrix formulas are used."""
from collections import Counter
from itertools import combinations
import json
from pathlib import Path


def forest_monomials(n):
    m=2*n
    edges=[e for i in range(n) for e in [(n,i),(i,(i+1)%n)]]
    rims=sum(1<<i for i in range(1,m,2))
    out=[]
    for mask in range(1<<m):
        parts=list(range(n+1))
        for i,(u,v) in enumerate(edges):
            if not mask>>i&1:continue
            a,b=parts[u],parts[v]
            if a==b:break
            parts=[a if c==b else c for c in parts]
        else:out.append(mask^rims)
    return out


def coefficients(support,m,i,j,additional):
    powers=[3**k for k in range(m)]
    sections=[Counter() for _ in range(4)]
    for mon in support:
        sec=((mon>>i)&1)+2*((mon>>j)&1)
        exp=sum(v for k,v in enumerate(powers) if k!=i and k!=j and mon>>k&1)
        sections[sec][exp]+=1
    sections[0][0]+=additional
    out=Counter()
    for a,b,sign in [(1,2,1),(0,3,-1)]:
        for e,w in sections[a].items():
            for f,v in sections[b].items():out[e+f]+=sign*w*v
    return {k:v for k,v in out.items() if v}


def main():
    n_cases=0; example=None
    for n in range(3,7):
        support=forest_monomials(n)
        for i in [0,1]:  # rotations generate all starting edges of either type
            for j in range(2*n):
                if j==i:continue
                for additional in [0,1]:
                    vals=coefficients(support,2*n,i,j,additional)
                    n_cases+=1
                    if i%2==j%2:
                        assert min(vals.values())>0
                    else:
                        spoke,rim=(i,j) if i%2==0 else (j,i)
                        incident=spoke//2 in {rim//2,(rim//2+1)%n}
                        assert (max(vals.values())<0)==incident
                        if n==3 and not incident:
                            term=sum(3**idx for idx in range(2*n) if idx not in {spoke,rim})
                            assert -vals[term]==additional-2
                            if additional==0 and example is None:
                                example=dict(n=n,spoke_or_rim_indices=[i,j],
                                             exponents=[term//(3**idx)%3 for idx in range(2*n)],
                                             coefficient_of_physical_sign=-vals[term])
    assert example
    report={"exact_polynomial_tests":n_cases,"sizes":[3,4,5,6],"lambda_endpoints":[0,1],
            "mixed_negative_coefficient_example":example}
    Path(__file__).with_name("symbolic-results.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    print(report)


if __name__=="__main__":main()
