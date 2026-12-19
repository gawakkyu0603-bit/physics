"""Integer verification of the improved rank-four realization.
SPDX-License-Identifier: Apache-2.0
"""
import json
from fractions import Fraction as F
from pathlib import Path
from lower27 import SITES, positive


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


def realize():
    data = json.loads(Path(__file__).with_name('upper.json').read_text(encoding='ascii'))
    d, x, u, t = [data[k] for k in ('D', 'X', 'U', 'tri')]
    assert d == 10**12 and len(t) == 4
    prec = F('5e-12')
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
        bound = F('.3439395905')**2*d**4
        assert bound.denominator == 1
        positive([[(int(bound)*(i == j)-a, -b) for j, (a, b) in enumerate(row)]
                  for i, row in enumerate(g)])
    assert F('.3439395905')+9*prec < F('.343939591')
    print('Polar correction gives a rank-four code strictly inside radius 0.343939591.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O or -OO.')
    realize()
