"""Finite certificate accompanying the analytical Brownian-milestone result. Python 3.10+."""
from collections import Counter, defaultdict
from itertools import product
from math import log


def reduced_words(size):
    words = [()]
    for _ in range(size):
        words = [w + (c,) for w in words for c in range(6) if c not in w[-2:]]
    return words


def make_necklace(m):
    edges = defaultdict(list)
    for w in reduced_words(m):
        edges[w[:-1]].append(w[1:])
    stack, circuit = [min(edges)], []
    while stack:
        v = stack[-1]
        if edges[v]:
            stack.append(edges[v].pop())
        else:
            circuit.append(stack.pop())
    cycle = list(reversed(circuit))
    assert cycle[0] == cycle[-1]
    return tuple(v[0] for v in cycle[:-1])


def factors(c, size):
    extended = c + c[:size-1]
    return Counter(extended[i:i+size] for i in range(len(c)))


def word_weights(c, steps):
    # An event-anchored word's exact probability has denominator len(c)*4**steps
    # for p=3/4. All possible initial sites and chronological step paths are summed.
    weights = Counter()
    for jumps in product((-1, 1), repeat=steps):
        offsets = [0]
        for sign in jumps:
            offsets.append(offsets[-1] + sign)
        mass = 3**jumps.count(1)
        for i in range(len(c)):
            weights[tuple(c[(i+s) % len(c)] for s in offsets)] += mass
    assert sum(weights.values()) == len(c) * 4**steps
    return weights


def check(m):
    c = make_necklace(m)
    assert len(c) == 30 * 4**(m-2)
    assert factors(c, m) == Counter(reduced_words(m))
    extensions = factors(c, m+1)
    w = min(w for w in extensions if w[::-1] not in extensions)
    for n in range(1, m):
        weights = word_weights(c, n)
        assert all(value == weights[labels[::-1]] for labels, value in weights.items())
    weights = word_weights(c, m)
    assert weights[w] == 3**m and weights[w[::-1]] == 1
    # v=log(3), D=a=1. The general proof treats real v, D, a and all m.
    rate = log(3) / (0.75-0.25)
    inferred = rate * (0.75-0.25) * log(weights[w] / weights[w[::-1]])/m
    assert abs(inferred - log(3)**2) < 1e-14
    return (f'm={m}, sites={len(c)}, reversible_passage_depths=1..{m-1}, '
            f'first_witness={"".join(map(str,w))}, ratio={weights[w]}/{weights[w[::-1]]}, '
            f'sigma={inferred:.12f}')


if __name__ == '__main__':
    for order in (3, 4, 5):
        print(check(order))
