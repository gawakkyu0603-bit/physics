# SPDX-License-Identifier: Apache-2.0
"""Direct, rational tests of the four- and five-receiver witnesses."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

LABELS = range(3)
PAIRS = list(product(LABELS, repeat=2))
CORR = F(2, 21)

def target(alpha, p, q):
    alpha = F(alpha)
    a, x = p
    b, y = q
    if a == x and b == y:
        return CORR
    if p != q:
        return F(0)
    return (alpha if (x-a) % 3 == 1 else 5-alpha)/21

def sector_vector(t):
    """Unnormalized all-ones vector on the sector with tail counts t."""
    for a in LABELS:
        for word in product(LABELS, repeat=sum(t)+1):
            if all(word.count(j) == t[j]+(j == a) for j in LABELS):
                yield a, word

def marginal(terms, slot):
    out = defaultdict(F)
    for weight, support in terms:
        assert weight >= 0
        by_tail = defaultdict(list)
        for a, word in support:
            tail = word[:slot] + word[slot+1:]
            by_tail[tail].append((a, word[slot]))
        for pairs in by_tail.values():
            for p, q in product(pairs, repeat=2):
                out[p, q] += weight
    return out

def extension(t_values, coeff, alpha):
    terms = [(coeff, tuple(sector_vector(t))) for t in t_values]
    base = marginal(terms, 0)
    m = sum(t_values[0])+1
    for a in LABELS:
        for direction in (1, -1):
            j = (a+direction) % 3
            weight = target(alpha, (a,j), (a,j))-base[(a,j), (a,j)]
            assert weight >= 0
            terms.append((weight, ((a, (j,)*m),)))
    return terms

def validate(m, alpha, terms):
    assert sum(weight*len(support) for weight, support in terms) == 1
    assert all(len(support) == len(set(support)) for _, support in terms)
    for slot in range(m):
        out = marginal(terms, slot)
        assert all(out[p,q] == target(alpha, p, q)
                   for p,q in product(PAIRS, repeat=2))
        for a,b in PAIRS:
            assert sum(out[(a,j),(b,j)] for j in LABELS) == F(a == b, 3)
    print(f"m={m}, alpha={alpha}: all {m} x 81 entries verified; trace 1")

def ratio(t, direction):
    return sum(F(t[(a+direction)%3], t[a]+1) for a in LABELS)


if not __debug__:
    raise RuntimeError("Checks require assertions. Run without -O.")


def main():
    a4 = F(4)
    validate(4, a4, extension([(1,1,1)], F(1,63), a4))
    counts = [t for t in product(range(5), repeat=3) if sum(t) == 4]
    assert len(counts) == 15
    for direction in (1, -1):
        bound = min(ratio(t, direction) for t in counts)
        assert bound == F(11,6)
        assert {t for t in counts if ratio(t, direction) == bound} == {
            (2,1,1), (1,2,1), (1,1,2)}
    required = CORR*F(11,6)
    actual = 3*(5-a4)/21
    assert required == F(11,63) and actual == F(9,63) and required > actual
    print(f"m=5, alpha=4: required={required}, actual={actual}, gap={required-actual}")
    boundary = F(34,9)
    validate(5, boundary,
             extension([(2,1,1), (1,2,1), (1,1,2)], F(1,378), boundary))


if __name__ == "__main__":
    main()
