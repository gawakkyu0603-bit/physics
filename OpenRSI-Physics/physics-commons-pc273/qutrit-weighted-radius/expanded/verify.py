"""PC-273. Rational block certificate for the closed radius 1/75.
Yohtaro Soga, 2026. SPDX-License-Identifier: Apache-2.0

Run with python -B verify.py. No third-party modules or numerical tolerances.
Index the columns 0,1,2 and the sites 1,...,11 in the printed table.
"""
import csv
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from pathlib import Path


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def transpose(x):
    return [list(t) for t in zip(*x)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def scale(a, x):
    return [[a*t for t in row] for row in x]


def add(*args):
    return [[sum(t) for t in zip(*rows)] for rows in zip(*args)]


def blocks(a, b, c, d):
    return [x+y for x, y in zip(a, b)] + [x+y for x, y in zip(c, d)]


def inverse(x):
    n = len(x)
    m = [list(map(Q, row))+v for row, v in zip(x, eye(n))]
    det = Q(1)
    for k in range(n):
        i = next(i for i in range(k, n) if m[i][k])
        if i != k:
            m[k], m[i] = m[i], m[k]
            det = -det
        pivot = m[k][k]
        det *= pivot
        m[k] = [t/pivot for t in m[k]]
        for i in range(n):
            if i != k:
                m[i] = [t-m[i][k]*u for t, u in zip(m[i], m[k])]
    return det, [row[n:] for row in m]


def positive(a, label):
    require(a == transpose(a), label + ' symmetry')
    while a:
        p = a[0][0]
        require(p > 0, label + ' Schur pivot')
        a = [[x-row[0]*y/p for x, y in zip(row[1:], a[0][1:])] for row in a[1:]]


def quad(x, a, y):
    return dot(x, [dot(row, y) for row in a])


def physical(lam, q0, q1):
    # Hermitian J on one column, stored as real part and imaginary part.
    a, b, c, e = lam
    u, v = 1/q0, 1/q1
    k = u*b+v*a
    real = [[4*u*a, 0, 2*u*c, 2*u*e],
            [0, 4*v*b, 2*v*c, 2*v*e],
            [2*u*c, 2*v*c, k, 0], [2*u*e, 2*v*e, 0, k]]
    imag = [[0, 0, 2*u*e, -2*u*c],
            [0, 0, -2*v*e, 2*v*c],
            [-2*u*e, 2*v*e, 0, v*a-u*b],
            [2*u*c, -2*v*c, u*b-v*a, 0]]
    return real, imag


def diag_form(m):
    return blocks(add(m[0], m[2]), m[2], m[2], add(m[1], m[2]))


def run():
    delta, r, omega = Q(1, 75), Q('.197'), Q('1.02')
    R, P, K = Q('.862'), Q('7.05'), Q('2.43')
    T, B, C = Q('13.76'), Q('9.87'), Q('1.26')
    a, eps = Q('.817'), Q('8.5')*delta
    q = [[Q(t, 1000) for t in row] for row in ((145, 162, 53), (302, 285, 53))]
    with Path(__file__).with_name('sites.csv').open(encoding='ascii', newline='') as f:
        rows = [list(map(int, row)) for row in list(csv.reader(f))[1:]]
    sites, cols = range(11), range(3)
    pairs = list(combinations(cols, 2))
    require([row[0] for row in rows] == list(range(1, 12)), 'sites')
    g = [row[1] for row in rows]
    require(''.join(map(str, g)) == '01221220110', 'partition')
    d = [[Q(t, 100) for t in row[6:]] for row in rows]
    require(all(len(t) == 3 and min(t) >= 1 for t in d), 'metric')
    h = [[x*x+y*y, u*u+v*v, x*u+y*v, x*v-y*u] for _, _, x, y, u, v, *_ in rows]
    require(max(max(row[:2]) for row in h) == 18, 'operator norms')
    group = [[s for s in sites if g[s] == j] for j in cols]
    mat = [[int(k == j) for k in g] for j in cols]
    mat += [[h[s][l]*(int(g[s] == j)-int(g[s] == 2)) for s in sites]
            for j in (0, 1) for l in range(4)]
    det, inv = inverse(mat)
    w = [sum(row[:3]) for row in inv]
    require(det == -841793640 and min(w) > 0, 'base')
    lam = [sum(w[s]*h[s][l] for s in group[0]) for l in range(4)]
    b = [[t-z for t, z in zip(row, lam)] for row in h]
    for ix in group:
        require(sum(w[s] for s in ix) == 1, 'normalization')
        require(all(sum(w[s]*b[s][l] for s in ix) == 0 for l in range(4)), 'means')
    print('Base determinant', det, 'minimum weight', min(w))
    print('Common mean', *lam)

    def covariance(ix, k):
        v = [w[s]/d[s][k] for s in ix]
        z = transpose([b[s] for s in ix])
        return [[sum(t*u*y for t, u, y in zip(v, x, l))-dot(v, x)*dot(v, l)/sum(v)
                 for l in z] for x in z]

    cov = [[covariance(ix, k) for k in cols] for ix in group]
    diag = [cov[j][j] for j in cols]
    gd = scale(4, diag_form(diag))
    go = {(i, j): scale(2, add(cov[i][j], cov[j][i])) for i, j in pairs}
    positive(add(scale(R*R, gd), scale(-1, diag_form([eye(4)]*3))), 'inverse diag')
    for ij in pairs:
        positive(add(scale(R*R, go[ij]), scale(-1, eye(4))), 'inverse off')
    positive(add(scale(T*T, eye(4)), scale(-4, add(*diag))), 'trace')
    require(all(dot(b[s], b[s]) < (B*min(d[s]))**2 for s in sites), 'site norms')
    require((eps/delta-delta)**2 > 72 and eps > delta**2, 'perturbation')
    require((T*r+B*r*r)/3+2*eps < C, 'trace ratio')
    require(omega**2 > 1+r*r and a*a > Q(2, 3), 'square roots')
    print('Right inverse, trace and scalar bounds passed')

    require(sum(map(sum, q)) == 1 and min(map(min, q)) > 0, 'weights')
    require(max(map(sum, transpose(q))) == Q('.447'), 'column sums')
    require(1+Q('.447')*r*r < Q('1.009')**2, 'physical inputs')
    js = [physical(lam, q[0][k], q[1][k]) for k in cols]
    positive(add(scale(P*P, gd), scale(-1, diag_form([z[0] for z in js]))), 'P diag')
    for i, j in pairs:
        # 2 P0^2 G_ij - J_j - conjugate(J_i)
        re = add(scale(2*P*P, go[i, j]), scale(-1, add(js[i][0], js[j][0])))
        im = add(js[i][1], scale(-1, js[j][1]))
        positive(blocks(re, scale(-1, im), im, re), 'P off')
    print('Physical test passed in four real blocks of order 8')

    di = inverse(gd)[1]
    oi = {ij: inverse(go[ij])[1] for ij in pairs}
    gaps = []
    for s in sites:
        z = [Q(0)]*4
        v = [b[s]+z, z+b[s], [-x for x in b[s]]*2]
        tau = R*(a*C+delta*omega*(h[s][0]+h[s][1])/(2*r))
        costs = [K*t-tau for t in d[s]]
        require(min(costs) > 0, 'row majorant')
        for i, j in combinations_with_replacement(cols, 2):
            n = quad(v[i], di, v[j])
            if i < j:
                n += quad(b[s], oi[i, j], b[s])
            gaps.append((costs[i]*costs[j]-n, s+1, i, j))
    gap, site, i, j = min(gaps)
    require(len(gaps) == 66 and gap > Q('.025'), 'rank-one coefficient')
    require((site, i, j) == (8, 1, 1), 'minimum location')
    print('66 positive gaps. Minimum at site', site, 'columns', i, j)
    print('Minimum gap times 10^6, rounded down', gap*10**6 // 1)
    bound = Q('1.009')*P*delta + K*r*r + 3*R*delta*omega*(r+delta*omega)
    require(bound == Q(2456982347, 12500000000) < r, 'closed ball')
    print('Self-map bound', bound, 'slack', r-bound)
    det5, inv5 = inverse([[1]+h[i-1] for i in (3, 6, 7, 9, 10)])
    infnorm = max(sum(map(abs, row)) for row in inv5)
    require(det5 == 30864 and infnorm == Q(2636, 1929), 'independence')
    require(4*eps*infnorm < 1, 'perturbed independence')
    print('Independence determinant', det5, 'inverse norm', infnorm)
    print('All rational checks passed for radius', delta)


if __name__ == '__main__':
    run()
