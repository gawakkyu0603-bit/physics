"""PC-273. Exact exclusion outside the local chart for loss of independence.

Only the proposed multipliers use floating point. Every accepted bound
uses integer arithmetic, including the comparisons over entire cubes.
Run with python -B cover.py. No third-party packages.
SPDX-License-Identifier: Apache-2.0
"""
from functools import lru_cache
from itertools import product
from math import ceil
from sites import SITES, CENTER, SCALE

NUM = CENTER[-1] + 1000
DEN = SCALE
R = NUM/DEN
L = 1 << 40
CORNERS = list(product((0, 1), repeat=3))
LOCAL = CENTER[:3]


def proposed(a, b, o, x, y):
    """Choose diagonal dual variables by alternating scalar minimizations."""
    t = abs(o)**2
    x, y = x/R, y/R
    q = max(-b, abs(y)+abs(o), 1.e-12)
    for _ in range(20):
        p = max(-a, t/q+abs(x+o*y/q), 1.e-12)
        q = max(-b, t/p+abs(y+o.conjugate()*x/p), 1.e-12)
    p = max(-a, t/q+abs(x+o*y/q), 1.e-12)
    return max(0., p+a), max(0., q+b)


def upper(h, site, n):
    # Matrix H here is 2*n*L times the Hermitian matrix in the paper.
    a, b, c, d = h
    a, b, c, d = 2*L*a, 2*L*b, L*c, L*d
    x, y, u, v = site
    i, j = a*x+c*u+d*v, a*y+c*v-d*u
    k, l = c*x-d*y+b*u, c*y+d*x+b*v
    constant = x*i+y*j+u*k+v*l
    unit = n*L
    alpha, beta = proposed(a/unit, b/unit, complex(c, -d)/unit,
                           complex(i, j)/unit, complex(k, l)/unit)
    alpha, beta = ceil(alpha*unit)+n, ceil(beta*unit)+n
    # No assumption about the quality of the proposal from here on.
    assert alpha >= 0 and beta >= 0
    p, q = alpha-a, beta-b
    det = p*q-c*c-d*d
    assert p > 0 and det > 0
    top = q*(i*i+j*j)+p*(k*k+l*l)+2*(i*(c*k+d*l)+j*(c*l-d*k))
    return constant - ((-top)//det) - ((-(alpha+beta)*NUM**2)//DEN**2)


@lru_cache(None)
def vertex(h, n):
    if n > 1 and all(t % 2 == 0 for t in h):
        return vertex(tuple(t//2 for t in h), n//2)
    neg = tuple(-t for t in h)
    return (tuple(upper(h, site, n) for site in SITES),
            tuple(upper(neg, site, n) for site in SITES))


def in_chart(axis, lo, n):
    # The positive b face is negated when b is normalized to -1.
    return axis == 1 and all(
        abs(-e*SCALE-u*n)*10**11 <= n*SCALE
        for t, u in zip(lo, LOCAL) for e in (t, t+2))


def face(axis):
    todo = [(1, (-1, -1, -1))]
    split = outside = inside = depth = 0
    while todo:
        n, lo = todo.pop()
        depth = max(depth, n.bit_length()-1)
        assert depth <= 48
        if in_chart(axis, lo, n):
            inside += 1
            continue
        table = []
        for corner in CORNERS:
            xyz = tuple(t+2*e for t, e in zip(lo, corner))
            table.append(vertex(xyz[:axis]+(n,)+xyz[axis:], n))
        # One and the same pair must work at all eight vertices.
        if any(all(p[i]+q[j] < 0 for p, q in table)
               for i in range(11) for j in range(11) if i != j):
            outside += 1
            continue
        split += 1
        todo.extend((2*n, tuple(2*(t+e) for t, e in zip(lo, corner)))
                    for corner in CORNERS)
    assert outside+inside == 7*split+1
    print('Face', axis, 'subdivisions', split, 'excluded', outside,
          'local', inside, 'max depth', depth)
    return inside


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O or -OO.')
    assert sum(face(axis) for axis in range(4)) > 0
    print('All four faces covered at radius', NUM, '/', DEN)
