# SPDX-License-Identifier: Apache-2.0
"""Finite checks of the PC-91069 exclusion. Standard library, Python 3."""
from collections import defaultdict
from itertools import product


def det(p, q):
    """Laurent determinant. Dots in these tests use z d/dz, omitting i."""
    out = defaultdict(int)
    for j, (x, y) in p.items():
        for k, (u, v) in q.items():
            out[j+k] += x*v-y*u
    return {k: x for k, x in out.items() if x}


def euler(p):
    return {j: (j*x, j*y) for j, (x, y) in p.items()}


def sample():
    count = 0
    for m in range(1, 18):
        for b in range(-m+1, m):
            for x, y in [(1, 2), (-3, 5), (2, 0)]:
                p = {j: (j*x, j*y) for j in range(b+1, m+1)}
                p[b] = (-y, x)
                p[b-1] = (1, 1)
                v = euler(p)
                a = det(p, v)
                assert max(a) == m+b
                assert a[m+b] == (b-m)*m*(x*x+y*y)
                c = det(v, euler(v))
                assert c.get(m+b, 0) == m*b*a[m+b]
                assert max(c, default=-999) < m+b if b == 0 else max(c) == m+b
                count += 1
    return count


def bounds():
    triples = 0
    surviving = 0
    for m, d, b in product(range(1, 65), range(64), range(-64, 64)):
        p = m-d
        s = p+b
        if min(p, s) <= 0 or b >= m:
            continue
        triples += 1
        assert s-d < 2*s  # excludes null horizontal leading vector
        if 2*p != 2*s:  # no cancellation for nonnull leading vector
            continue
        assert b == 0
        if s % 2:  # (4) impossible
            continue
        surviving += 1
        assert m+2*s-1-d < 2*m+s
        assert 2*s-2*d < 2*m+s
        assert 2*m > s
    return triples, surviving


def null_control():
    # Formal Laurent model of the leading balance in (5) only. Take
    # N=(0,z^m,0) and u=(z^s,0,i(z^s-1)). Then N.u=0 here, so
    # the constant term in the Gram identity is absent. The squared
    # cross product still has degree 2m+s, not 2m+2s.
    count = 0
    for s, d in product(range(2, 32, 2), range(8)):
        m = s+d
        a = defaultdict(int)
        for j, v in [(m+s, 1), (m, -1)]:
            for k, w in [(m+s, 1), (m, -1)]:
                a[j+k] -= v*w
        a[2*m+2*s] += 1
        assert {j: v for j, v in a.items() if v} == {2*m+s: 2, 2*m: -1}
        count += 1
    return count


if __name__ == '__main__':
    print('Laurent determinant samples:', sample())
    total, left = bounds()
    print('Degree triples:', total, 'residual cases:', left)
    print('Null control samples:', null_control())
