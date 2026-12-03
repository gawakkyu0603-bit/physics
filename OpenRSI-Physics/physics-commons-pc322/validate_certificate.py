# SPDX-License-Identifier: Apache-2.0
"""Independent standard-library checker of colored supersets and the resulting cardinality obstruction."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json
import sys

def verify(path):
    result=json.loads(path.read_bytes())
    pool=result["rays"]
    n=len(pool)
    # Check geometry, colorings and all constraints independently of the SAT solver.
    V=set(range(1,n+1))
    def ip(i,j):
        a,b=pool[i-1],pool[j-1]
        return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
    edges={(i,j) for i,j in combinations(range(1,n+1),2) if ip(i,j)==0}
    triads={t for t in combinations(range(1,n+1),3) if all(p in edges for p in combinations(t,2))}
    masks=[]
    forced=set(result.get("forced",[]))
    for cut in result["cuts"]:
        missing,ones=set(cut["exclude"]),set(cut["ones"])
        assert missing<=V and ones<=V-missing
        assert all(not({i,j}<=ones) for i,j in edges)
        assert all(len(set(t)&ones)==1 for t in triads if not(set(t)&missing))
        if missing.isdisjoint(forced):
            masks.append(sum(1<<(i-1) for i in missing))

    def simplify(family):
        # A hit to a smaller clause hits all its supersets.
        keep=[]
        for m in sorted(set(family),key=lambda m:(m.bit_count(),m)):
            if all((x&m)!=x for x in keep):
                keep.append(m)
        return tuple(keep)

    @lru_cache(None)
    def base_colorable(mask):
        selected={i for i in range(1,n-1) if (mask>>(i-1))&1}
        clauses=[tuple(-i for i in edge) for edge in edges if set(edge)<=selected]
        clauses.extend(tri for tri in triads if set(tri)<=selected)
        def solve(formula):
            if not formula:return True
            q=min(formula,key=len)
            if not q:return False
            for i in q:
                reduced=[tuple(x for x in row if x!=-i) for row in formula if i not in row]
                if solve(reduced):return True
            return False
        return solve(clauses)

    conditional=result.get("base_colorable",False)
    @lru_cache(None)
    def possible(family,budget,chosen):
        if not family:return not conditional or base_colorable(chosen)
        if budget<=0:return False
        clause=family[0]
        bits=[1<<i for i in range(n) if clause>>i&1]
        for bit in bits:
            reduced=tuple(mask for mask in family if mask&bit==0)
            if possible(reduced,budget-1,(chosen|bit) if conditional else 0):return True
        return False

    assert not possible(simplify(masks),result["bound"]-len(forced),0)
    print(path.name,n,"rays",len(edges),"edges",len(triads),"triads",len(masks),"checked colorings",possible.cache_info().currsize,"hitting subproblems")
if __name__=="__main__":
    for name in sys.argv[1:]:
        verify(Path(name))

