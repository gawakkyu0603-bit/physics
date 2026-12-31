"""Exact diagnostics for half.md. Run with python -I -B check-half.py."""

from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod


def check(condition):
    if not condition:
        raise ArithmeticError("a finite check failed")


def rotation(a, b, c):
    check(a*a + b*b == c*c)
    return [[F(a, c), F(b, c)], [F(-b, c), F(a, c)]]


def tensor(a, b):
    return [[x*y for x in r for y in s] for r in a for s in b]


def psd(a):
    """Use all principal minors in dimensions at most four."""
    for k in range(1, len(a)+1):
        for rows in combinations(range(len(a)), k):
            if sum((-1)**sum(x > y for x, y in combinations(cols, 2))
                   * prod(a[i][j] for i, j in zip(rows, cols))
                   for cols in permutations(rows)) < 0:
                return False
    return True


def list_flow(measure, demand):
    """Lists with identical sets of labels share their outgoing support."""
    graph = defaultdict(dict)
    source, sink = "source", "sink"

    def edge(u, v, capacity):
        graph[u][v], graph[v][u] = capacity, F(0)

    for labels, mass in measure.items():
        edge(source, labels, mass)
        for j in labels:
            edge(labels, j, F(2))
    for j, bound in enumerate(demand):
        edge(j, sink, bound)
    while True:
        prior = {source: None}
        queue = deque([source])
        while queue and sink not in prior:
            u = queue.popleft()
            for v, residual in graph[u].items():
                if residual > 0 and v not in prior:
                    prior[v] = u
                    queue.append(v)
        if sink not in prior:
            break
        path = []
        v = sink
        while v != source:
            u = prior[v]
            path.append((u, v))
            v = u
        gain = min(graph[u][v] for u, v in path)
        for u, v in path:
            graph[u][v] -= gain
            graph[v][u] += gain
    for j, required in enumerate(demand):
        check(graph[j][sink] == 0)
        check(sum(graph[j][s] for s in measure if j in s) == required)
    for labels, mass in measure.items():
        check(sum(graph[j][labels] for j in labels) <= mass)


def experiment(k, vector, m):
    # The matrix k acts coherently on the equal-label subspace.
    # Here m denotes the list size M, not the number of communication bits.
    n = len(k)
    indices = range(n)
    c = F(m, 2*m-1)
    inp = [v*v for v in vector]
    proposal = [[k[y][b]**2 for y in indices] for b in indices]
    output = [sum(k[y][b]*vector[b] for b in indices)**2 for y in indices]
    check(sum(inp) == sum(output) == 1)
    for i, j in product(indices, repeat=2):
        check(sum(row[i]*row[j] for row in k) == int(i == j))
    measure = defaultdict(F)
    for entries in product(indices, repeat=m):
        measure[frozenset(entries)] += sum(
            inp[b]*prod(proposal[b][j] for j in entries) for b in indices)
    check(sum(measure.values()) == 1)
    singular = noncommuting = need_slack = 0
    for mask in range(1 << n):
        s = {j for j in indices if mask & (1 << j)}
        # Compression of the output projection, and the two diagonal bounds.
        l = [[sum(k[y][i]*k[y][j] for y in s) for j in indices] for i in indices]
        d = [m*sum(proposal[b][y] for y in s) for b in indices]
        harmonic = [z/(c+(1-c)*z) for z in d]
        for upper in ([F(1)]*n, d, harmonic):
            check(psd([[upper[i]*int(i == j)-l[i][j]
                        for j in indices] for i in indices]))
        singular += int(0 in d)
        noncommuting += int(any((d[i]-d[j])*l[i][j] != 0
                                for i, j in product(indices, repeat=2)))
        for z, h in zip(d, harmonic):
            check(c*h <= 1-(1-z/m)**m)
        hit = sum(prob for labels, prob in measure.items() if labels & s)
        check(hit == sum(inp[i]*(1-(1-d[i]/m)**m) for i in indices))
        mass = sum(output[i] for i in s)
        check(c*mass <= hit)
        need_slack += int(mass > hit)
    list_flow(measure, [c*p for p in output])
    return 1 << n, singular, noncommuting, need_slack


def main():
    rotations = [rotation(*triple) for triple in
                 ((1, 0, 1), (3, 4, 5), (5, 12, 13), (24, 7, 25))]
    cases = [([[F(1)]], [F(1)], 1)]
    cases.extend((r, row, 2) for r in rotations for u in rotations for row in u)
    cases.extend((tensor(r, u), row, 4)
                 for r, u in product(rotations, repeat=2)
                 for row in tensor(rotations[1], rotations[3]))
    totals = tuple(map(sum, zip(*(experiment(*case) for case in cases))))
    check(all(totals))
    print("exact list flows", len(cases))
    print("subset checks, singular D, noncommuting L and D, unit-factor failures", totals)
    count = 0
    for m in (1, 2, 4, 8, 16, 32):
        for transcript, j in product(range(m), repeat=2):
            possible = [k for k in range(m) if (j+k) % m == transcript]
            check(len(possible) == 1 and (transcript-possible[0]) % m == j)
            count += 1
    print("coherent index checks", count)


if __name__ == "__main__":
    main()
