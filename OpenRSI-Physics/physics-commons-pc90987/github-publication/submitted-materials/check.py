"""PC-90987. Exact quotient certificate and independent full-torus tests.

Run with assertions enabled. Optional --mask L writes binary rows to stdout,
in order z*L+y with x increasing within a row.
"""
from collections import Counter, deque
from itertools import product
from math import gcd
import sys

ROWS = {
    0: (0, 2, 18, 22, 26, 30, 32, 34, 36, 38),
    3: (13, 15, 17, 19, 21, 23, 25, 29, 33, 37),
    4: (0, 4, 8),
    5: (11, 15, 19),
    6: (0, 4, 36),
    7: (7, 11, 15),
}
CENTERS = {(a, b) for a in ROWS for b in ROWS[a]}
ANCHORS = {(0, 0), (3, 15)}
VECTORS = ((-2, -9), (1, 0), (0, 1))


def certificate():
    def nearby(p, step):
        a, b = p
        for i, (v, w) in enumerate(VECTORS):
            for sign in (-1, 1):
                r = step * sign
                yield i, sign, ((a + r * v) % 8, (b + r * w) % 40)

    assert len(CENTERS) == 32
    assert all((a+b) % 2 == 0 for a,b in CENTERS)
    hist = Counter()
    edges = set()
    for a, b in product(range(8), range(40)):
        if (a+b) % 2 == 0:
            continue
        qq = [(i, s, q) for i, s, q in nearby((a,b), 1) if q in CENTERS]
        hist[len(qq)] += 1
        assert 1 <= len(qq) <= 2
        if len(qq) == 2:
            (i,s,q), (j,t,r) = qq
            assert i == j and s == -t and q != r
            edges.add(frozenset((q,r)))
    assert hist == {1:128, 2:32} and len(edges) == 32
    graph = {p:{q for i,s,q in nearby(p,2) if q in CENTERS} for p in CENTERS}
    assert edges == {frozenset((p,q)) for p in graph for q in graph[p]}
    leaves = {p for p in graph if len(graph[p]) == 1}
    assert len(leaves) == 8
    assert all(graph[p].isdisjoint(leaves) for p in leaves)
    core = CENTERS - leaves
    assert all(len(graph[p] & core) == 2 for p in core)
    words = ((0,0), (3,15))
    seen = set()
    for start, sign in zip(words, (1,-1)):
        p = start
        disp = [0,0,0]
        for i, s in [(1,-sign)]*2 + [(0,sign)]*5 + [(2,sign)]*5:
            assert p in core and p not in seen
            seen.add(p)
            q, = (q for j,t,q in nearby(p,2) if j == i and t == s)
            assert q in graph[p]
            disp[i] += 2*s
            p = q
        assert p == start and disp == [10*sign,-4*sign,10*sign]
    assert seen == core
    print("quotient: 32 centers, 128 single and 32 double contacts, 8 leaves")
    print("two disjoint 12-cycles, displacements +(10,-4,10) and -(10,-4,10)")


def construct(L):
    assert L >= 40 and L % 40 == 0
    mask = bytearray(L**3)
    deleted = set()
    for z, y, x in product(range(L),repeat=3):
        i = (z*L + y)*L + x
        if (x+y+z) % 2 == 1:
            mask[i] = 1
            continue
        q = ((y-2*x) % 8, (z-9*x) % 40)
        if q in ANCHORS and x < 10 and y < L//5:
            deleted.add((x,y,z))
        elif q in CENTERS:
            mask[i] = 1
    return mask, deleted


def full(L):
    mask, cut = construct(L)
    N = L**3
    assert len(cut) == L*L//80
    assert sum(mask) == 3*N//5-len(cut)
    # Check the translates of all cuts directly on the original lattice.
    order = L//gcd(L,10,4,10)
    reached = set()
    for x,y,z in cut:
        for j in range(order):
            p = ((x+10*j)%L, (y-4*j)%L, (z+10*j)%L)
            assert p not in reached
            reached.add(p)
    assert len(reached) == 2*N//320

    # Independent graph test uses only occupancy and cubic periodic adjacency.
    def neighbors(i):
        for stride in (1,L,L*L):
            t = i//stride % L
            yield i + (1 if t < L-1 else 1-L)*stride
            yield i - (1 if t else 1-L)*stride

    occupied = sum(mask)
    degree = bytearray(N)
    queue = deque()
    for i, present in enumerate(mask):
        if present:
            degree[i] = sum(mask[j] for j in neighbors(i))
            if degree[i] < 2:
                queue.append(i)
    edges = sum(degree)//2
    assert 3*N-6*occupied+edges == 0  # vacant-vacant edges
    peeled = 0
    while queue:
        i = queue.popleft()
        assert mask[i] and degree[i] <= 1
        mask[i] = 0
        peeled += 1
        for j in neighbors(i):
            if mask[j]:
                degree[j] -= 1
                if degree[j] == 1:
                    queue.append(j)
    assert peeled == occupied and not any(mask)
    assert occupied-edges == 5*len(cut)
    print(f"L={L}: occupied={occupied}, deficit={len(cut)}, "
          f"components={occupied-edges}, peeled={peeled}, remainder=0")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without optimization.")
    if len(sys.argv) == 3 and sys.argv[1] == "--mask":
        length = int(sys.argv[2])
        data, _ = construct(length)
        for i in range(0, len(data), length):
            print("".join(map(str,data[i:i+length])))
    elif len(sys.argv) == 1:
        certificate()
        for length in (40,80):
            full(length)
    else:
        raise SystemExit("usage: python -B check.py [--mask L]")
