# SPDX-License-Identifier: Apache-2.0
"""Independent exact verification of Horodecki-state sharing via equality graphs.

No guessed count statistics are used to build the components or evaluate costs.
The index of |a,b1,...,bm> is the integer with these ternary digits, a first.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run without -O.")

def equality_components(m):
    """Use the rank-one marginal block to link forced equal Gram vectors."""
    dim = 3**(m+1)
    unit = 3**m
    graph = {i: set() for i in range(dim)}
    for site in range(m):
        stride = 3**site
        for word in range(unit):
            if (word // stride) % 3:
                continue
            equal = {word + a*(unit+stride) for a in range(3)}
            for i in equal:
                graph[i].update(equal)
    seen = set()
    for i in range(dim):
        if i in seen:
            continue
        stack = [i]
        group = {i}
        while stack:
            k = stack.pop()
            for j in graph[k] - group:
                group.add(j)
                stack.append(j)
        seen.update(group)
        yield group

def cost(c, m):
    """Count strong, weak, matched slots directly for every connected set."""
    hist = []
    for k in range(m):
        counter = Counter((i // 3**m, i // 3**k % 3) for i in c)
        matched, = set(counter[a, a] for a in range(3))
        assert matched > 0
        hist.append(tuple(sum(counter[a,(a+s)%3] for a in range(3))
                          for s in (-1,1)) + (matched,))
    (weak,strong,exact), = set(hist)
    return Q(weak,exact), Q(strong,exact)

def minimizers(m):
    allc = list(equality_components(m))
    singles = [c for c in allc if len(c)==1]
    assert len(singles)==3*2**m
    assert all(all(i // 3**k % 3 != i // 3**m for k in range(m))
               for c in singles for i in c)
    costs = [(c,cost(c,m)) for c in allc if len(c)>1]
    assert len(costs)==m*(m+1)//2
    bound = tuple(min(pair[j] for _,pair in costs) for j in [0,1])
    assert bound[0]==bound[1]
    opt = [c for c,pair in costs if pair==bound]
    print("m",m,"singletons",len(singles),"other components",len(costs),
          "minima",bound[0],"common minimizer sizes",[len(c) for c in opt])
    return bound[0],opt

def check_marginals(m, terms, scale, numerator):
    """Form the extension directly as an integer sparse matrix, trace by digits."""
    whole = defaultdict(int)
    for c, coeff in terms:
        assert isinstance(coeff,int) and coeff>=0
        for i in c:
            for j in c:
                whole[i,j] += coeff
    assert sum(w for (i,j),w in whole.items() if i==j)==scale
    target = [[0]*9 for _ in range(9)]
    for a in range(3):
        for b in range(3):
            target[4*a][4*b] = 2*scale//21
        for s,weight in [(1,numerator),(-1,5*scale//21-numerator)]:
            u = 3*a+(a+s)%3
            target[u][u] = weight
    for k in range(m):
        p = 3**k
        unit = 3**m
        pairs = [(3*(i//unit)+(i//p)%3, (i%unit)-p*((i//p)%3))
                 for i in range(3**(m+1))]
        marginal = [[0]*9 for _ in range(9)]
        for (i,j),w in whole.items():
            x,r = pairs[i]
            y,t = pairs[j]
            if r==t:
                marginal[x][y] += w
        assert marginal==target
        for a in range(3):
            for b in range(3):
                assert sum(marginal[3*a+j][3*b+j] for j in range(3))==scale//3*(a==b)
    print("m",m,"alpha",Q(21*numerator,scale),"verified",81*m,"entries")

def certificate(m, scale, plus, pad):
    ratio, c = minimizers(m)
    if m==5:
        assert ratio==Q(11,6) and len(c)==3 and all(len(y)==80 for y in c)
        gap = ratio*Q(2,21)-Q(3,21)
        assert gap==Q(2,63)
        print("m=5, alpha=4: contradiction margin",gap)
    if m==4:
        assert ratio==Q(3,2) and len(c)==1 and len(c[0])==36
    lower = Q(2,3)*ratio
    assert Q(21*plus,scale)==5-lower
    for direction in [-1,1]:
        terms = [(y,1) for y in c]
        for a in range(3):
            idx = a*(3**m) + ((a+direction)%3)*(3**m-1)//2
            terms.append(({idx},pad))
        check_marginals(m,terms,scale,plus if direction==1 else 5*scale//21-plus)

if __name__=="__main__":
    certificate(4,63,12,9)
    certificate(5,378,68,46)
