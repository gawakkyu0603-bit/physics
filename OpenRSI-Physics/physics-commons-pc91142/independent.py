"""Independent finite tests by a last-deletion recursion and truth tables."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product


@lru_cache(None)
def fails(w):
    # If i goes last, both subwords must have failed with i intact.
    return not w or any(x <= len(w) + 1 and fails(w[:i]) and fails(w[i+1:])
                        for i, x in enumerate(w))


def replace(w, i, x):
    return w[:i] + (x,) + w[i+1:]


def big(w, k):
    return [(l, r) for l in range(len(w)) for r in range(l+k, len(w)+1)
            if fails(w[l:r])]


def split_check(w, intervals, k):
    # Detector using only interval membership, independent of the deletion order.
    S = set(intervals)
    if max(l for l, r in S) < min(r for l, r in S):
        return False
    assert any((l, i) in S and (i+e, r) in S
               for l, r in S for e in (0, 1) for i in range(l+k, r-k-e+1))
    return True


def load(w, i, held):
    # Use the maximal failed adjacent subwords in each direction.
    n = len(w)
    left = max([j for j in held if j < i] + [-1]) + 1
    right = min([j for j in held if i < j] + [n])
    a = min(l for l in range(left, i+1) if fails(w[l:i]))
    b = max(r for r in range(i+1, right+1) if fails(w[i+1:r]))
    return b - a + 1


def check_pair(w, i, j, m, k, inspect_section=True):
    a, b = load(w, i, [j]), load(w, j, [i])
    A, B = load(w, i, []), load(w, j, [])
    strict = a < A < m and b < B < m
    if inspect_section:
        T = {}
        for x, y in product(range(1, m+1), repeat=2):
            ok = fails(replace(replace(w, i, x), j, y))
            assert ok == ((x <= a and y <= B) or (x <= A and y <= b))
            T[x, y] = int(ok)
        energy = sum((T[x, y]+T[x+1, y+1]-T[x+1, y]-T[x, y+1])**2
                     for x, y in product(range(1, m), repeat=2))
        assert energy <= 3
        if max(A, B) < m:
            assert energy == 1+2*strict
    if not strict:
        return 0, 0
    d = j - i
    assert min(A, B) >= d+2
    assert any(fails(w[i+1:r]) for r in range(j+1, len(w)+1))
    assert any(fails(w[l:j]) for l in range(i+1))
    intervals = big(w, k)
    x = max(l for l, r in intervals)
    if x >= min(r for l, r in intervals):
        return 1, 0
    if d >= k:
        assert i < x < j
    if abs(i-x) > abs(j-x):
        i, j, A = j, i, B
    for v in range(1, A+1):
        u = replace(w, i, v)
        assert fails(u) and load(u, i, []) == A
        J = big(u, k)
        xx = max(l for l, r in J)
        assert xx < min(r for l, r in J)
        assert set(J) <= set(intervals)
        assert x-2*k <= xx <= x
        if d >= 8*k:
            assert d <= 4*abs(j-xx) <= 5*d
    return 1, A


def test(m, n, k):
    alphabet = tuple(range(1, m+1))
    # Every internally failed substring at the same location must have the
    # same number of completions to a fully failed word, irrespective of ranks.
    completions = {(l, r): Counter() for l in range(n) for r in range(l+1, n+1)}
    full = pairs = strict = images = bad = 0
    for w in product(alphabet, repeat=n):
        if not fails(w):
            continue
        full += 1
        for (l, r), C in completions.items():
            if fails(w[l:r]):
                C[w[l:r]] += 1
        bad += split_check(w, big(w, k), k)
        for i, j in combinations([s for s in range(n) if w[s] == 1], 2):
            pairs += 1
            v, z = check_pair(w, i, j, m, k)
            strict += v
            images += z
    totals = [1] + [sum(fails(w) for w in product(alphabet, repeat=d)) for d in range(1,n+1)]
    for (l, r), C in completions.items():
        assert len(C) == totals[r-l] and len(set(C.values())) == 1
    print("m n k, full, bad, pair sections, strict, images", m, n, k,
          full, bad, pairs, strict, images)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    for params in [(4, 6, 2), (5, 7, 2), (7, 5, 2), (6, 6, 3)]:
        test(*params)
        fails.cache_clear()
    for d, k in [(25, 3), (42, 5), (81, 8)]:
        # No eligible internal site except the center. Both ends are weak.
        w = (1,) + tuple(2 + abs(i-d//2) for i in range(1,d)) + (1,)
        assert fails(w)
        assert check_pair(w, 0, d, d+3, k, False) == (1, d+2)
        print("long d k images", d, k, d+2)
        fails.cache_clear()
