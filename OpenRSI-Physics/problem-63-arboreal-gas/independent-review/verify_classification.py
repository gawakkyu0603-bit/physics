"""All coefficient signs from direct forest expansion; both endpoint parameters."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
from verify import forest_support


def sectors(terms, n, i, j):
    positions = [p for p in range(2*n) if p not in (i, j)]
    codes = [0]
    for k, p in enumerate(positions):
        codes += [e + 3**k for e in codes]
    parts = [[], [], [], []]
    for m in terms:
        base = sum(((m>>p)&1) << k for k,p in enumerate(positions))
        parts[((m>>i)&1) + 2*((m>>j)&1)].append(codes[base])
    return parts, positions


def check(n):
    terms = forest_support(n)
    count, neg_count = 0, 0
    for i,j in combinations(range(2*n),2):
        (a,b,c,d), bg = sectors(terms,n,i,j)
        delta = Counter(p+q for p in b for q in c)
        delta.subtract(p+q for p in a for q in d)
        mixed = i%2 != j%2
        s, r = ((i//2,j//2) if not i%2 else (j//2,i//2))
        bad = mixed and s not in (r,(r+1)%n)
        if bad:
            # Keep the observed rim r and its two neighbours as border rims.
            # These additional rims belong to the two separate remaining arcs.
            a0, b0 = (r+1)%n, (r-1)%n
            target = {2*r,2*((r+1)%n),2*a0+1,2*b0+1}
            assert target <= set(bg)
            witness = sum(3**bg.index(p) for p in target)
        for lam in (0,1):
            if lam:
                delta.subtract(d)
            neg = any(((-v) if mixed else v)<0 for v in delta.values())
            assert neg == bad
            if bad:
                assert -delta[witness] == lam-2
            neg_count += neg
            count += 1
    return {"pair_parameter_cases":count,"with_negative_coefficient":neg_count}


if __name__ == "__main__":
    results = {n:check(n) for n in range(3,7)}
    result = json.dumps(results,indent=2)+"\n"
    Path(__file__).with_name("classification-checks.json").write_text(result,encoding="utf8")
    print(result)
