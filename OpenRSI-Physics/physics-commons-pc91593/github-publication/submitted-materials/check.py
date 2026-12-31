"""Exact finite checks of classical.md. Python 3, standard library only."""

from collections import deque
from fractions import Fraction as F
from itertools import product
from math import prod


def require(ok):
    if not ok:
        raise ArithmeticError("failed identity or inequality")


def rotation(a, b, c):
    require(a*a + b*b == c*c)
    return [[F(a, c), F(b, c)], [F(-b, c), F(a, c)]]


def tensor(x, y):
    return [[a*b for a in row for b in line] for row in x for line in y]


def capacities(inp, proposal, target, m):
    """Edmonds-Karp flow. The input and output layers both have size n here."""
    n = len(inp)
    source, sink = 2*n, 2*n+1
    vertices = range(2*n+2)
    cap = [[F(0) for _ in vertices] for _ in vertices]
    for i in range(n):
        cap[source][i] = inp[i]
        for j in range(n):
            cap[i][n+j] = m * inp[i] * proposal[i][j]
        cap[n+i][sink] = target[i]/2
    total = F(0)
    while True:
        pred = {source: None}
        queue = deque([source])
        while queue and sink not in pred:
            i = queue.popleft()
            for j in vertices:
                if j not in pred and cap[i][j] > 0:
                    pred[j] = i
                    queue.append(j)
        if sink not in pred:
            break
        edges = []
        j = sink
        while j != source:
            i = pred[j]
            edges.append((i, j))
            j = i
        gain = min(cap[i][j] for i, j in edges)
        total += gain
        for i, j in edges:
            cap[i][j] -= gain
            cap[j][i] += gain
    require(total == F(1, 2))
    return [[cap[n+j][i]/inp[i] if inp[i] else F(0) for j in range(n)]
            for i in range(n)]


def check_case(matrix, amplitudes, m, enumerate_lists=False):
    """A coherent unitary after restriction to the equal-label input space."""
    n = len(matrix)
    indices = range(n)
    inp = [v*v for v in amplitudes]
    require(sum(inp) == 1)
    for i, j in product(indices, repeat=2):
        require(sum(row[i]*row[j] for row in matrix) == int(i == j))
    # A row of K indexed by y acts into a distinct output flag on Alice's side.
    # T(y|b) = |K_yb|^2 gives weighted row cost at most m.
    proposal = [[row[i]**2 for row in matrix] for i in indices]
    for j in indices:
        require(sum(matrix[j][i]**2 / proposal[i][j]
                    for i in indices if proposal[i][j]) <= m)
    target = [sum(k*v for k, v in zip(row, amplitudes))**2 for row in matrix]
    require(sum(target) == 1)
    cuts = need_slack = 0
    for mask in range(1 << n):
        subset = [j for j in indices if (mask >> j) & 1]
        cost = sum(inp[i]*min(1, m*sum(proposal[i][j] for j in subset))
                   for i in indices)
        mass = sum(target[j] for j in subset)
        require(mass <= 2*cost)
        cuts += 1
        need_slack += int(mass > cost)
    w = capacities(inp, proposal, target, m)
    for j in indices:
        require(sum(inp[i] * w[i][j] for i in indices) == target[j]/2)
    trials = 0
    for i in indices:
        require(all(0 <= w[i][j] <= m*proposal[i][j] for j in indices))
        s = sum(w[i])
        require(0 <= s <= 1)
        first = sum((1-s/m)**k for k in range(m))/m
        require(first >= 1-(1-F(1, m))**m)
        if enumerate_lists:
            success = [F(0) for _ in indices]
            for entries in product(indices, repeat=m):
                surviving = prod(proposal[i][j] for j in entries)
                for j in entries:
                    accept = w[i][j]/(m*proposal[i][j]) if proposal[i][j] else F(0)
                    success[j] += surviving*accept
                    surviving *= 1-accept
                trials += 1
            require(success == [first*x for x in w[i]])
    return cuts, need_slack, trials


def main():
    rotations = [rotation(*triple) for triple in
                 ((1, 0, 1), (3, 4, 5), (5, 12, 13), (24, 7, 25))]
    cases = [([[F(1)]], [F(1)], 1, True)]
    cases.extend((r, row, 2, True) for r in rotations for u in rotations for row in u)
    for i, (a, b) in enumerate(product(rotations, repeat=2)):
        rows = tensor(rotations[1], rotations[3])
        cases.extend((tensor(a, b), row, 4, i == 7) for row in rows)
    stats = [check_case(*case) for case in cases]
    cuts, slack, trials = map(sum, zip(*stats))
    require(slack > 0)
    print("coherent instances", len(cases))
    print("subset checks", cuts)
    print("subsets violating the factor-one cut bound", slack)
    print("proposal lists expanded", trials)
    # Fixing a transcript l leaves exactly one k per input j, with the same
    # amplitude for every j. Bob's correction is a permutation.
    count = 0
    for m in (1, 2, 4, 8, 16, 32):
        for l, j in product(range(m), repeat=2):
            labels = [k for k in range(m) if (j+k) % m == l]
            require(labels == [(l-j) % m] and (l-labels[0]) % m == j)
            count += 1
    print("coherent index checks", count)


if __name__ == "__main__":
    main()
