"""Exact checks for decoder.md. Run python -I -B check-decoder.py."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil


def check(statement):
    if not statement:
        raise ArithmeticError("decoder check failed")


# Real 2-by-2 matrices in row order. The operator inequalities test all states.
I = tuple(map(Q, (1, 0, 0, 1)))
O = tuple(map(Q, (0, 0, 0, 0)))


def scale(c, a):
    return tuple(c * x for x in a)


def add(*matrices):
    return tuple(map(sum, zip(*matrices)))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def mul(a, b):
    u, v, w, z = a
    p, q, r, s = b
    return u*p + v*r, u*q + v*s, w*p + z*r, w*q + z*s


def adj(a):
    return a[0], a[2], a[1], a[3]


def psd(a):
    u, v, w, z = a
    return u >= 0 and z >= 0 and v == w and u*z >= v*w


def proj(u, v):
    return scale(Q(1, u*u + v*v), (u*u, u*v, u*v, v*v))


def coefficient(m, t, n):
    h = 1 - Q(n-1, n)**m
    r = 1 - t / (2*(n-1))
    step = (1-h)*r*r
    target = m/(m+t)
    check(0 <= r < 1 and 0 <= step < 1 and h/(1-step) > target)
    c, depth = Q(0), 0
    while c < target:
        c = h + step*c
        depth += 1
    return h, r, c, depth


def instrument(t, n):
    # Pick rational F first. Construct D so that F=(I+D)^(-1/2).
    p = (proj(1, 0), proj(3, 4))
    g = [scale(Q(1, 10+i), a) for i, a in enumerate(p)]
    d = [scale(Q(10+i, 9+i)**2 - 1, a) for i, a in enumerate(p)]
    check(psd(sub(scale(t, I), add(*d))))
    check(mul(*d) != mul(*d[::-1]))
    dummy = scale(Q(1, n-2), sub(scale(t/2, I), add(*g)))
    g.extend([dummy] * (n-2))
    check(add(*g) == scale(t/2, I))
    f = [sub(I, a) for a in g]
    e = [sub(I, mul(a, a)) for a in f]
    check(all(psd(a) for a in g + f + e))
    for x in range(2):
        check(mul(add(I, d[x]), e[x]) == d[x])
        check(psd(sub(d[x], scale(2, g[x]))))
    return g, f, e


def designated_effect(entries, x, f, e):
    # A path of failures followed by the first intended test.
    a = I
    for i in entries:
        a = mul(f[i], a)
    return a, mul(adj(a), mul(e[x], a))


def test_prefixes(m, t, n):
    g, f, e = instrument(t, n)
    _, r, _, _ = coefficient(m, t, n)
    paths = 0
    for x in range(2):
        others = [i for i in range(n) if i != x]
        mean = add(scale(r, I), scale(Q(1, n-1), g[x]))
        power = I
        for k in range(4):
            total, success = O, O
            for indices in product(others, repeat=k):
                a, b = designated_effect(indices, x, f, e)
                total = add(total, a)
                success = add(success, b)
                paths += 1
            count = (n-1)**k
            check(total == scale(count, power))
            jensen = mul(power, mul(e[x], power))
            check(psd(sub(success, scale(count, jensen))))
            check(psd(sub(jensen, scale(r**(2*k), e[x]))))
            power = mul(mean, power)
    return paths


def test_arrays(m, t, n):
    _, f, e = instrument(t, n)
    h, _, c, depth = coefficient(m, t, n)
    count = n**(m*depth)
    for x in range(2):
        histogram = Counter()
        success = O
        for array in product(range(n), repeat=m*depth):
            if x not in array:
                continue
            k, col = divmod(array.index(x), m)
            previous = array[col:k*m:m]
            histogram[k, col, previous] += 1
            success = add(success, designated_effect(previous, x, f, e)[1])
        for k, col in product(range(depth), range(m)):
            weight = (1-h)**k * Q(n-1, n)**col / n
            for seq in product((i for i in range(n) if i != x), repeat=k):
                check(histogram[k, col, seq] == count * weight / (n-1)**k)
        check(psd(sub(success, scale(count*c, e[x]))))
    return count


if __name__ == "__main__":
    values = [Q(1, 2), Q(1), Q(2), Q(3), Q(4)]
    cases = [(m, t, max(4, 2*ceil(t))) for m, t in product((1, 2, 4, 8), values)]
    print("parameter triples", len(cases))
    print("ordered failure paths", sum(test_prefixes(*z) for z in cases))
    for t in (Q(1), Q(2)):
        print("M=2, t=", t, "full arrays per real label", test_arrays(2, t, 4))
