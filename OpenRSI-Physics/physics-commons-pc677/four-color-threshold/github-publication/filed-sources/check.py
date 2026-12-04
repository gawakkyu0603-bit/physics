"""Independent finite checks on the equal-color product graph and four-letter cycles."""
from collections import Counter, deque
from itertools import product, permutations
from math import log
import json


def ternary_increment(a, b):
    return ((b - a + 1) % 3) - 1


def inconsistent_lift(word):
    """Detect unequal displacements for a same-start, same-end pair of matching raw-step packets."""
    n = len(word)
    queue = deque([(0, 0)])
    potential = {(0, 0): 0}
    while queue:
        i, j = queue.popleft()
        for a, b in product((-1, 0, 1), repeat=2):
            x, y = (i+a) % n, (j+b) % n
            if word[x] != word[y]:
                continue
            difference = potential[i, j] + a - b
            if (x, y) in potential:
                if potential[x, y] != difference:
                    return True
            else:
                potential[x, y] = difference
                queue.append((x, y))
    return False


def binary_or_ternary(n):
    totals = Counter()
    for tail in product(range(3), repeat=n-1):
        word = (0,) + tail
        edges = list(zip(word, word[1:] + word[:1]))
        w3 = sum(ternary_increment(a, b) for a, b in edges)
        assert w3 % 3 == 0
        flows = Counter(edges)
        assert all(flows[i,(i+1)%3]-flows[(i+1)%3,i] == w3 // 3 for i in range(3))
        assert inconsistent_lift(word) == (w3 == 0)
        totals["winding" if w3 else "fold"] += 3
    return dict(totals)


def alphabet4(m):
    # Start from admissible words themselves. An independent cycle-splicing algorithm.
    letters = range(4)
    words = list(permutations(letters, 2))
    while len(words[0]) < m:
        words = [w+(a,) for w in words for a in letters if a not in w[-2:]]
    outgoing = {}
    for w in words:
        outgoing.setdefault(w[:-1], []).append(w[1:])
    cycle = [min(outgoing)]
    while any(outgoing[v] for v in cycle):
        at = next(i for i, v in enumerate(cycle) if outgoing[v])
        v = cycle[at]
        insert = []
        while outgoing[v]:
            v = outgoing[v].pop(0)
            insert.append(v)
        assert v == cycle[at]
        cycle[at+1:at+1] = insert
    assert all(not values for values in outgoing.values()) and cycle[0] == cycle[-1]
    word = [v[0] for v in cycle[:-1]]
    n = len(word)
    assert n == 12 * 2**(m-2)
    for k in range(1, m+2):
        counts = Counter(tuple(word[(i+j) % n] for j in range(k)) for i in range(n))
        symmetric = all(v == counts[w[::-1]] for w, v in counts.items())
        assert symmetric == (k <= m)
        if k == m:
            assert set(counts) == set(words) and max(counts.values()) == 1
    assert all(any(word[i] != word[(t-i)%n] for i in range(n)) for t in range(n))
    return n


if __name__ == "__main__":
    rows = {str(n): binary_or_ternary(n) for n in range(2, 10)}
    # Index-0 symmetry covers all three choices of its color.
    counts = [sum(row.values()) for row in rows.values()]
    assert counts == [3**n for n in range(2, 10)]
    print(json.dumps({"all_ternary_words": sum(counts), "by_number_of_sites": rows,
                      "four_letter_cycle_sizes": {m: alphabet4(m) for m in range(3, 9)},
                      "binary_choice_KL_nats_for_three_sites_at_halfstep_odds_2": (8-1)/(8+1)*log(8)},
                     indent=2))
