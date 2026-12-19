"""Rational local certificate for the first loss of product independence.
All sites are numbered 1 to 11. Run python -B boundary.py.
SPDX-License-Identifier: Apache-2.0
"""
from fractions import Fraction as Q
from sites import SITES, CENTER, SCALE

ACTIVE = {  # sign, two circle parameters times 10^15, multipliers times 10^14
    3: ( 1, 1127717634671110, -4337365942636292, 244967137121520, 288010233938313),
    4: (-1, 472582672760125, -315100879664696, 199178753217153, 195936116420820),
    6: ( 1, 480979372671604, 586095005388029, 199009376589042, 335869232889740),
    8: (-1, -728592128080070, 124327221086552, 144012710584227, 195616581363773),
    9: ( 1, -518788689766650, -2600656958787398, 110154457366723, 106153394808746),
}
OTHER = {  # trial directions times 100
    1: (-62, -77, 91, 21), 2: (-96, -25, -67, -57),
    5: (89, -43, 59, -12), 7: (81, -57, 21, 82),
    10: (-89, 43, -48, -16), 11: (-14, -98, 6, -21),
}


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def norm2(u):
    return dot(u, u)


def inverse(a):
    n = len(a)
    m = [list(map(Q, row))+[Q(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        assert m[i][i]
        m[i] = [x/m[i][i] for x in m[i]]
        for j in range(n):
            if i != j:
                m[j] = [x-m[j][i]*y for x, y in zip(m[j], m[i])]
    return [row[n:] for row in m]


def circle(t):
    q = Q(t, SCALE)
    return [(1-q*q)/(1+q*q), 2*q/(1+q*q)]


def run():
    a, c, d, t, r = [Q(m, SCALE) for m in CENTER]
    eps, eta = Q('1e-12'), Q('1e-8')
    assert 0 < r-eta < r+eta < 1
    assert (abs(a)+eta)**2+1+((abs(c)+eta)**2+(abs(d)+eta)**2)/2 < 4
    assert all(norm2(s) <= 36 for s in SITES)
    assert set(ACTIVE).isdisjoint(OTHER) and set(ACTIVE) | set(OTHER) == set(range(1, 12))

    def apply(w):
        x, y, u, v = w
        return [a*x+(c*u+d*v)/2, a*y+(c*v-d*u)/2,
                (c*x-d*y)/2-u, (c*y+d*x)/2-v]

    def shift(k, z):
        return [x+r*y for x, y in zip(SITES[k-1], z)]

    jac = []
    for k, (s, b1, b2, m1, m2) in ACTIVE.items():
        z = circle(b1)+circle(b2)
        assert norm2(z[:2]) == norm2(z[2:]) == 1
        w = shift(k, z)
        x, y, u, v = w
        h = apply(w)
        alpha, beta = Q(m1, 10**14), Q(m2, 10**14)
        assert Q('.6')-6*eta > Q('.5')
        g = alpha-s*r*r*a-Q('.6')
        l = beta+s*r*r-Q('.6')
        assert min(alpha, beta, g) > 0 and g*l > r**4*(c*c+d*d)/4
        res = [s*r*f-j*q for f, j, q in zip(h, [alpha]*2+[beta]*2, z)]
        assert norm2(res) < eps**2
        # Support excess at this test direction is at most 2 ||res||^2.
        assert abs(dot(w, h)-t)+2*eps**2 < Q('1e-13')
        jac.append([s*m for m in [x*x+y*y, x*u+y*v, x*v-y*u, -1, 2*dot(z, h)]])
    b = inverse(jac)
    assert max(sum(map(abs, row)) for row in b) < 2
    assert min(b[-1]) > Q('0.005')
    # Explicit Lipschitz and contraction checks from the text.
    assert eps+36*eta < Q('4e-7')
    assert 4*Q('4e-7') < Q('2e-6')
    assert Q('2e-6')+2*eta < Q('3e-6')
    grad = 3*16*Q('3e-6')+2*(16*Q('2e-6')+32*eta+4*Q('3e-6'))
    assert grad < Q('0.0005')
    assert 2*Q('1e-13')/(1-Q('0.001')) < Q('1e-12')
    assert 2*Q('0.001')/(1-Q('0.001')) < Q('0.005')
    assert Q('1e-13')+192*Q('1e-11') < eta
    for k, trial in OTHER.items():
        z = [Q(j, 100) for j in trial]
        assert max(norm2(z[:2]), norm2(z[2:])) < 1
        w = shift(k, z)
        x = SITES[k-1]
        f0, f1 = dot(x, apply(x))-t, dot(w, apply(w))-t
        assert f0*f1 < 0 and min(abs(f0), abs(f1)) > Q('.08') > 193*eta
    print('Five active rows, six strict crossings and the local inverse tests passed.')
    print('All five entries of the last inverse row exceed 1/200.')
    print('Independence threshold strictly between', CENTER[4]-1000,
          'and', CENTER[4]+1000, 'in units of 10^-15.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O or -OO.')
    run()
