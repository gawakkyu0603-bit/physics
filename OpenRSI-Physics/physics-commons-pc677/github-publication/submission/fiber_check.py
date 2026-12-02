"""Independent checks of PC-677's orientation ambiguity and reversal geometry."""
from collections import defaultdict
from itertools import permutations
from random import Random


def independent_cycle(m, rng):
    vertices = list(permutations(range(6), 2))
    for _ in range(m - 3):
        vertices = [w + (x,) for w in vertices for x in range(6) if x not in w[-2:]]
    edges = {w: [w[1:] + (x,) for x in range(6) if x not in w[-2:]] for w in vertices}
    for destinations in edges.values():
        rng.shuffle(destinations)
    path, result = [vertices[0]], []
    while path:
        if edges[path[-1]]:
            path.append(edges[path[-1]].pop())
        else:
            result.append(path.pop()[0])
    return tuple(result[-1:0:-1])


def exercise(m, seed):
    rng = Random(seed)
    c = independent_cycle(m, rng)
    n = len(c)
    lookup = {tuple(c[(i + j) % n] for j in range(m)): i for i in range(n)}
    assert len(lookup) == n
    longest = m
    for w, i in lookup.items():
        start = lookup[w[::-1]] + m - 1
        length = m
        while length < n and c[(i + length) % n] == c[(start - length) % n]:
            length += 1
        longest = max(longest, length)
        assert length < n
    # Keep integer displacement sets for all short paths reporting the same word.
    states = {(i, (c[i],), 0) for i in range(n)}
    for _ in range(7):
        states = {((i+s) % n, w+(c[(i+s) % n],), d+s)
                  for i,w,d in states for s in (-1, 1)}
        possibilities = defaultdict(set)
        for _, w, d in states:
            possibilities[w].add(d)
        assert all(len({abs(d) for d in ds}) == 1 for ds in possibilities.values())
        assert max(max(ds)-min(ds) for ds in possibilities.values()) <= 2*(longest-1)
    return n, longest


for order in (3, 4, 5):
    for seed in (27, 83):
        count, max_common = exercise(order, seed)
        print(f"order={order} seed={seed} sites={count} longest_mirror_match={max_common}")
