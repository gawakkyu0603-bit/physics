"""Exact finite checks of Sections 1-2 in lifting.md. Python standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt


def require(ok):
    if not ok:
        raise ArithmeticError("a lifting check failed")


# Real 2-by-2 matrices, row order. Choi matrices below are 4-by-4.
I = (F(1), F(0), F(0), F(1))
O = (F(0),) * 4


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def scale(c, a):
    return tuple(c * x for x in a)


def sub(a, b):
    return add(a, scale(-1, b))


def mul(a, b):
    u, v, w, z = a
    p, q, r, s = b
    return u*p+v*r, u*q+v*s, w*p+z*r, w*q+z*s


def inv(a):
    u, v, w, z = a
    return scale(F(1)/(u*z-v*w), (z, -v, -w, u))


def psd(a):
    n = isqrt(len(a))
    require(n*n == len(a))
    b = [list(a[i*n:i*n+n]) for i in range(n)]
    require(all(b[i][j] == b[j][i] for i in range(n) for j in range(i)))
    for k in range(n):
        d = b[k][k]
        if d < 0:
            return False
        if not d:
            if any(b[k][k+1:]):
                return False
            continue
        for i in range(k+1, n):
            for j in range(k+1, n):
                b[i][j] -= b[i][k]*b[k][j]/d
    return True


def choi(a):
    return tuple(x*y for x in a for y in a)


def matrix(u, v, a, b):
    p = scale(F(1, u*u+v*v), (u*u, u*v, v*u, v*v))
    return add(scale(a, p), scale(b, sub(I, p)))


def root(q):
    r = F(isqrt(q.numerator), isqrt(q.denominator))
    require(r*r == q)
    return r


DATA = [(1, 0, F(9, 16), F(1, 4)), (3, 4, F(25, 81), F(1, 16)),
        (5, 12, F(1, 16), F(1, 64)), (1, 1, F(1, 16), F(0))]


def bands(m):
    t = [matrix(*args) for args in DATA]
    require(psd(sub(I, add(*t))))
    require(mul(t[0], t[1]) != mul(t[1], t[0]))
    total = [O] * len(t)
    result = {}
    k = 1
    while k <= m:
        def value(q):
            if k == m:
                return root(m*q) if m*q <= 1 else F(0)
            return F(1) if F(1, 2*k) < q <= F(1, k) else F(0)
        ss = []
        for g, (u, v, a, b) in enumerate(DATA):
            p, q = value(a), value(b)
            s = matrix(u, v, p, q)
            pinv = matrix(u, v, 1/p if p else F(0), 1/q if q else F(0))
            projection = mul(s, pinv)
            total[g] = add(total[g], projection)
            require(mul(projection, projection) == projection)
            require(psd(sub(scale(2*k, t[g]), mul(s, s))))
            require(psd(sub(scale(F(1, k), I), mul(pinv, mul(t[g], pinv)))))
            ss.append(s)
        result[k] = ss
        k *= 2
    for g in range(len(t)):
        require(mul(t[g], total[g]) == t[g])
    return result


def check_decoder(k, ss):
    n = max(2*k+1, len(ss)+k)
    gs = [scale(F(1, 2), mul(s, s)) for s in ss]
    dummy = scale(F(1, n-len(ss)), sub(scale(k, I), add(*gs)))
    gs += [dummy] * (n-len(ss))
    fs = [sub(I, g) for g in gs]
    require(all(psd(a) for a in gs+fs))
    r = 1-F(k, n-1)
    h = 1-F(n-1, n)**k
    depth, c = 0, F(0)
    while c <= F(1, 3):
        depth += 1
        c = h + (1-h)*r*r*c
    arrays = n**(k*depth)
    paths = 0
    for g, s in enumerate(ss):
        others = [i for i in range(n) if i != g]
        mean = add(scale(r, I), scale(F(1, n-1), gs[g]))
        require(mean == scale(F(1, n-1), add(*(fs[i] for i in others))))
        previous = Counter()
        for array in product(range(n), repeat=k*depth):
            if g in array:
                row, col = divmod(array.index(g), k)
                previous[array[col:row*k:k]] += 1
        cumulative = (F(0),) * 16
        correction = I
        for j in range(max(depth, 4)):
            # The success operator is sqrt(3/4) times b.
            b = scale(r**j, mul(s, correction))
            require(b[1] == b[2])
            require(psd(sub(sub(I, mul(fs[g], fs[g])), scale(F(3, 4), mul(b, b)))))
            count = (n-1)**j
            summed = O
            average = (F(0),) * 16
            for sequence in product(others, repeat=j):
                p = I
                for label in sequence:
                    p = mul(fs[label], p)
                a = mul(b, p)
                summed = add(summed, a)
                average = add(average, choi(a))
                if j < depth:
                    require(F(previous[sequence], arrays) == h*(1-h)**j/count)
                    cumulative = add(cumulative, scale(F(previous[sequence], arrays), choi(a)))
                paths += 1
            require(summed == scale(count*r**j, s))
            require(psd(sub(average, scale(count*r**(2*j), choi(s)))))
            correction = mul(correction, inv(mean))
        require(psd(sub(scale(F(3, 4), cumulative), scale(F(1, 4), choi(s)))))
    print("K", k, "rows", depth, "arrays per label", arrays, "test paths", paths)


if __name__ == "__main__":
    for m in (1, 4):
        for k, ss in bands(m).items():
            print("M", m, end=" ")
            check_decoder(k, ss)
