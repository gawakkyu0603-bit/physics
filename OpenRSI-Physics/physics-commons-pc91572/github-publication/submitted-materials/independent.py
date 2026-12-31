"""Independent finite check for the small polymers in PC-91572."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations


@lru_cache(None)
def neighbors(v):
    i, j = v
    return ((i, j-1), (i, j+1), (i+(-1)**((i+j) % 2), j))


counts, visited = Counter(), Counter()


def tally(vertices, graph):
    # Enumerate all permitted edge deletions in the induced graph.
    degree3 = {x for x in vertices if len(graph[x]) == 3}
    edges = [(x, y) for x in degree3 for y in graph[x] if x < y and y in degree3]
    for k in range(1+len(edges)):
        for removed in combinations(edges, k):
            retained = {x: set(v) for x, v in graph.items()}
            for x, y in removed:
                retained[x].remove(y)
                retained[y].remove(x)
            if min(map(len, retained.values())) < 2:
                continue
            active, seen = [(0, 0)], {(0, 0)}
            while active:
                z = active.pop()
                for x in retained[z]:
                    if x not in seen:
                        seen.add(x)
                        active.append(x)
            if seen == vertices:
                counts[len(vertices), len(degree3)-2*k] += 1


def enumerate_sets(vertices, todo, forbidden, limit):
    visited[len(vertices)] += 1
    graph = {}
    for x in vertices:
        adjacent = neighbors(x)
        inside = [y for y in adjacent if y in vertices]
        if len(inside) < 2:
            if len(vertices) == limit or sum(y not in forbidden for y in adjacent) < 2:
                return
        graph[x] = inside
    if min(map(len, graph.values())) >= 2:
        tally(vertices, graph)
    if len(vertices) == limit:
        return
    # Generate connected vertex sets once, by the first included frontier point.
    remaining = set(todo)
    excluded = set(forbidden)
    while remaining:
        v = min(remaining)
        remaining.remove(v)
        options = set(neighbors(v)) - excluded - vertices
        enumerate_sets(vertices | {v}, remaining | options, excluded, limit)
        excluded.add(v)


if __name__ == "__main__":
    root = (0, 0)
    enumerate_sets({root}, set(neighbors(root)), set(), 12)
    print(sorted(counts.items()))
    expected = {(6, 0): 3, (10, 0): 15, (10, 2): 15, (12, 0): 12, (12, 2): 18}
    if counts != expected:
        raise ArithmeticError("unexpected count")
    w = F(27, 100)
    upper = sum(v*w**n for (n, b), v in counts.items()) + F(8, 9)*(3*w)**13
    print(upper)
    if not upper < F(58661, 1000000) < F(3, 50):
        raise ArithmeticError("wrong upper bound")
    enlarged = sum(v*w**n*F(3, 2)**(b//2) for (n, b), v in counts.items()) + F(8, 9)*(3*w)**13
    print(enlarged)
    if not enlarged < F(3, 50):
        raise ArithmeticError("branch estimate")
    print("Verified.")
