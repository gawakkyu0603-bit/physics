"""Exact exclusion and construction of rank-four codes. Python 3.10+.
SPDX-License-Identifier: Apache-2.0
"""
from fractions import Fraction as F
from pathlib import Path
import json
from sites import SITES

# The six entries in a row are jointly scaled. No division by 10^6 is needed.
PLANES = [
    (-470540, -47569, 66131, 25234, 5606775, 618925),
    (93865, 39601, -675249, -17023, 3229732, 4058633),
    (127034, 115715, 233675, 242929, 1984419, 2146758),
    (173135, -13971, 368632, -315851, 2645129, 2888328),
    (76506, -93776, 6811, 64711, 953858, 867443),
]


def exclude():
    assert all(sum(col) == 0 for col in list(zip(*PLANES))[:4])
    radius = F('0.24342')
    total = 0
    for a, b, c, d, s, t in PLANES:
        p, q = s-a, t-b
        det = 4*p*q-c*c-d*d
        assert min(s, t, p, det) > 0
        scores = []
        for x, y, u, v in SITES:
            m, n = x*x+y*y, u*u+v*v
            e = c*(x*u+y*v)+d*(x*v-y*u)
            scores.append(F(4*(q*s*s*m+p*t*t*n+s*t*e), det)-s*m-t*n)
        total += sorted(scores)[7]+(s+t)*radius**2
    assert total < 0
    print('Rank four excluded through', radius, 'with summed slack exceeding',
          (-total*1000//1), 'units of 1/1000 in the integer scaling.')


def gram(a, b):
    # Input is a pair of real integer matrices.
    p, q = a
    h, k = b
    t = list(zip(*h))
    w = list(zip(*k))
    def entry(x, y, u, v):
        return (sum(i*j+r*s for i, r, j, s in zip(x, y, u, v)),
                sum(i*s-r*j for i, r, j, s in zip(x, y, u, v)))
    return [[entry(x, y, u, v) for u, v in zip(t, w)] for x, y in zip(zip(*p), zip(*q))]


def positive(m):
    # Realify and test strict positivity by integer Schur complements.
    a = [[x for x, y in row] for row in m]
    b = [[y for x, y in row] for row in m]
    g = [x+[-u for u in y] for x, y in zip(a, b)]+[y+x for x, y in zip(a, b)]
    assert g == [list(col) for col in zip(*g)]
    while g:
        z = g[0][0]
        assert z > 0
        g = [[z*x-r[0]*y for x, y in zip(r[1:], g[0][1:])] for r in g[1:]]


def realize():
    data = json.loads(Path(__file__).with_name('rank4.json').read_text(encoding='ascii'))
    d, x, u, t = [data[k] for k in ('D', 'X', 'U', 'tri')]
    assert d == 10**10 and len(t) == 4
    prec = F('1e-8')
    for pair, size in [(x, 4), (u, 8)]:
        assert len(pair) == 2 and all(len(z) == 11 and all(len(v) == size for v in z) for z in pair)
        g = gram(pair, pair)
        loss = sum((a-d*d*(i == j))**2+b*b
                   for i, row in enumerate(g) for j, (a, b) in enumerate(row))
        assert loss < (prec*d*d)**2
    a, b, c, f = t
    assert a*a+b*b+c*c+f*f < 16*d*d
    for side in range(2):
        real, imag = [], []
        for i, site in enumerate(SITES):
            aa, bb = site[2*side:2*side+2]
            m, n, w = (a, 0, 0) if not side else (b, c, f)
            xx, yy = x[0][i], x[1][i]
            h, k = u[0][i], u[1][i]
            real.append([m*h[j]-n*k[j]+w*h[j+4]-d*(aa*xx[j]-bb*yy[j]) for j in range(4)])
            imag.append([n*h[j]+m*k[j]+w*k[j+4]-d*(bb*xx[j]+aa*yy[j]) for j in range(4)])
        g = gram((real, imag), (real, imag))
        bound = F('.34426')**2*d**4
        assert bound.denominator == 1
        positive([[(int(bound)*(i == j)-a, -b) for j, (a, b) in enumerate(row)]
                  for i, row in enumerate(g)])
    assert F('.34426')+9*prec < F('.3443')
    print('Polar correction gives a rank-four code strictly inside radius 0.3443.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O or -OO.')
    exclude()
    realize()
