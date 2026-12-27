"""Standard-library consistency tests for the prism count. Run without -O.

Exact rational and integer tests concern the finite algebra in the reduction.
The numerical quadratures only test the coefficient normalization.
"""
from fractions import Fraction as Q
from math import atan2, ceil, expm1, pi, sin, sinh, tanh


def strict_interval_count():
    # k=1, d=(j+1/2)*pi. The Dirichlet interval has index j.
    # Solving at the two end values gives the additional symmetric matrix
    # [[m1,(-1)^(j+1)],[(-1)^(j+1),m2]]. Include singular cases.
    checks = ties = 0
    for j in range(30):
        for m1 in (-1, 0, 1):
            for m2 in (-1, 0, 1):
                det = m1*m2-1
                extra = 1 if det < 0 else int(m1+m2 < 0)
                # arccot(m) = (2-m)*pi/4 for this set of m.
                phase = j + Q(1, 2) + Q(4-m1-m2, 4)
                assert j + extra == ceil(phase)-1
                if det == 0:
                    assert phase.denominator == 1
                    ties += 1
                checks += 1

    # More general phases, away from exact coincidences.
    for j in range(12):
        for theta in (0.13, 0.7, 1.65, 2.86):
            for m1 in (-45., -2.25, -0.1, 0., 4., 28.):
                for m2 in (-7., -0.5, 0., 0.5, 125.):
                    from math import cos
                    cot = cos(theta)/sin(theta)
                    tr = m1+m2+2*cot
                    det = m1*m2+(m1+m2)*cot-1
                    assert abs(det) > 1e-6
                    extra = 1 if det < 0 else 2*int(tr < 0)
                    phase = j+(theta+atan2(1,m1)+atan2(1,m2))/pi
                    assert j + extra == ceil(phase)-1
                    checks += 1
    print('Interval index tests', checks, 'including exact ties', ties)


def exact_forms():
    count = 0
    # Matrix (6) with r=exp(-kappa*d), kappa=1.
    for b in range(2, 40):
        for a in range(1, b):
            r = Q(a, b)
            diag, off = (1+r*r)/(1-r*r), -2*r/(1-r*r)
            assert diag+off == (1-r)/(1+r) < 1
            assert diag-off == (1+r)/(1-r) > 1
            count += 1
    print('Two-end matrix identities', count)

    # One trace coordinate coupled to a finite Dirichlet part.
    # The shifted form evaluated on (1, z) separates into m plus the
    # restricted form on z-w. Check derivatives in rational arithmetic.
    d, h = (-5, -1, 2, 7), (3, -4, 1, 2)
    count = 0
    for n in range(1, 101):
        s = Q(n, 9)
        if any(x+s == 0 for x in d):
            continue
        w = [-y/(x+s) for x, y in zip(d, h)]
        m = 2+s + sum(a*b for a,b in zip(h,w))
        mp = 1 + sum(b*b/(x+s)**2 for x,b in zip(d,h))
        mpp = -2*sum(b*b/(x+s)**3 for x,b in zip(d,h))
        assert mp == 1+sum(z*z for z in w)
        assert mpp == -2*sum(z*z/(x+s) for x,z in zip(d,w))
        assert abs(mpp) <= 2*mp/min(abs(x+s) for x in d)
        for k in (-2, 0, 3):
            z = [Q(i+k, 3) for i in range(4)]
            a = (2+s)*k*k + sum(2*k*hi*zi+(di+s)*zi**2
                                 for hi,di,zi in zip(h,d,z))
            assert a == m*k*k+sum((di+s)*(zi-k*wi)**2
                                  for di,zi,wi in zip(d,z,w))
            count += 1
    print('Shifted form and derivative identities', count)


def midpoint(f, stop, n=32768):
    from math import fsum
    return (stop/n)*fsum(f((i+0.5)*stop/n) for i in range(n))


def wedge():
    # The second integral follows from partial fractions for coth,
    # the Laplace transform of sin and the sine transform of 1/sinh.
    for p in (2, 2.1, 2.5, 3, 3.7, 4, 5, 6.23, 8, 11):
        def first(x):
            if p*x < 0.03:
                # Expansion of p*coth(p*x)-coth(x) through x^7.
                num = sum(a*(p**(2*j)-1)*x**(2*j-1) for j,a in
                          enumerate((1/3,-1/45,2/945,-1/4725),1))
            else:
                num = p/tanh(p*x)-1/tanh(x)
            return num/sinh(x)

        def second(v):
            return tanh(v/2)*(1/expm1(v/p)-1/expm1(v))

        a, b = midpoint(first, 40)/(2*pi), midpoint(second, 40*p)/(2*pi)
        assert abs(a-b) < 1e-10
        if isinstance(p, int):
            image = sum(1/sin(j*pi/p) for j in range(1,p))/4
            assert abs(a-image) < 1e-10
        print(f'p = {p:5},  C(pi/p) = {a:.12f},  difference = {abs(a-b):.2g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    strict_interval_count()
    exact_forms()
    wedge()
