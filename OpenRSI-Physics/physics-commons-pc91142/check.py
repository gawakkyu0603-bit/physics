"""Exact finite checks for the common-point argument. Standard library only."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def terminal(word, held=()):
    # Delete a single eligible site at a time, choosing the rightmost.
    alive = [-1, *range(len(word)), len(word)]
    while True:
        for r in range(len(alive)-2, 0, -1):
            j = alive[r]
            if j not in held and word[j] <= alive[r+1]-alive[r-1]:
                del alive[r]
                break
        else:
            return alive


@lru_cache(None)
def full(word):
    return len(terminal(word)) == 2


def load(alive, j):
    i = alive.index(j)
    return alive[i+1]-alive[i-1]


def common(word, k):
    # All internally failed intervals of length >= k. The word itself fails.
    left, right = 0, len(word)-1
    for j in range(len(word)-k, -1, -1):
        for end in range(j+k, len(word)+1):
            if full(word[j:end]):
                left = max(left, j)
                right = min(right, end-1)
                if left > right:
                    return None
    return left


def process(word, m, k, image, count):
    weak = [i for i, v in enumerate(word) if v == 1]
    if len(weak) < 2 or not full(word):
        return
    one = {i: terminal(word, [i]) for i in weak}
    x = common(word, k)
    for i, j in combinations(weak, 2):
        count[0] += 1
        both = terminal(word, [i, j])
        a, b = load(both, i), load(both, j)
        A, B = load(one[i], i), load(one[j], j)
        if max(A, B) >= m:
            count[1] += 1
        elif A > a and B > b:
            count[2] += 1
            d = j-i
            assert min(A, B) >= d+2
            assert not any(i < r <= j for r in one[i])
            assert not any(i <= r < j for r in one[j])
            if x is None:
                continue
            count[3] += 1
            if d >= k:
                assert i < x < j
            if abs(i-x) > abs(j-x):
                i, j, A = j, i, B
            for z in range(1, A+1):
                w = word[:i]+(z,)+word[i+1:]
                assert full(w) and w[j] == 1
                assert load(terminal(w, [i]), i) == A
                xx = common(w, k)
                assert xx is not None
                if d >= k:
                    assert abs(x-xx) <= 2*k
                if d >= 8*k:
                    assert d <= 4*abs(j-xx) <= 5*d
                    count[4] += 1
                assert i not in image[w, j]
                image[w, j][i] = Q(1, A)


def totals(words, m, n, k):
    count = [0]*5
    image = defaultdict(dict)
    for word in words:
        process(word, m, k, image, count)
    total = Q(0)
    H = 2*sum(Q(1, d) for d in range(1, 8*k))
    for contrib in image.values():
        score = sum(contrib.values())
        assert score <= H+6
        total += score
    assert total == count[3]
    print("m, n, k", m, n, k, "eligible, saturated, mutual, good, far images", *count)
    return count


def corner_case(d):
    # Two shields at rank d isolate a core with a unique ignition site.
    mid = d//2
    word = (1, d)+tuple(2+abs(i-mid) for i in range(2, d-1))+(d, 1)
    n = len(word)
    m = d+4
    assert n == d+1
    assert full(word)
    c = totals([word], m, n, 2)
    assert c == [1, 0, 1, 1, d+2]


def failures(n, m):
    # Independent last-gap enumeration. Record full counts at every length.
    S = []
    table = []
    for i in range(n+1):
        row = []
        for j in range(i):
            i0 = i-j-1
            row.append(S[j]*sum(c*max(m-2-j-z, 0)
                                for z, c in enumerate(table[i0])))
        S.append(m**i-sum(row))
        table.append(row+[S[-1]])
    return S


def ratios(m):
    M = m-2
    N = 2*m
    S = failures(N, m)
    q = [Q(1)]
    for i in range(1, M+1):
        v = 2*i*S[i-1]-sum((i-2-2*j)**2*S[j]*S[i-2-j]
                            for j in range(i-1))//2
        assert S[i] == v
        q.append(Q(S[i], i*S[i-1]))
        assert 1 <= q[-1] <= 2
    # Check the two uses of the central binomial estimate.
    seen = 0
    for a in range(1, N):
        for b in range(a, N+1):
            for e in (0, 1):
                n = a+b+e
                if n > N:
                    continue
                ratio = Q(m**e*S[a]*S[b], S[n])
                if b >= M:
                    assert ratio <= Q(S[a], m**a)
                elif 2*a <= M-e:
                    z = min(n, M)
                    ref = Q(m, z)**e*Q(2**a, comb(z-e, a))
                    assert ratio <= ref <= Q(m, 2**a)
                seen += 1
    print("Exact ratio checks", m, seen)


if __name__ == "__main__":
    for m, n, expected in [(4, 5, [636, 615, 16]), (5, 7, [62571, 57980, 3359])]:
        assert totals(product(range(1, m+1), repeat=n), m, n, 2)[:3] == expected
    for d in (16, 31, 48):
        corner_case(d)
    for m in (8, 19, 64):
        ratios(m)
