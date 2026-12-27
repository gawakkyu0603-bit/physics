"""PC-91136. Run python -B check.py. Standard library only.

The discrete identities and exponents use exact arithmetic. The flow checks
exercise the actual smooth formulas numerically, with the old conjugacy set
to the identity. None of these finite checks proves the infinite construction.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import atan2, cos, exp, floor, pi, sin, sqrt


def exact_identities():
    assert F(4, 10) - F(1, 2) == -F(1, 10)
    assert F(20, 41) * 2 == 1 - F(20, 41) / 20 == F(40, 41)
    count = 0
    for m in (7, 16, 21):
        a = 5
        values = [(j**3 + 7*j + 2) % 19 for j in range(m)]
        g = lambda j: values[j % m]
        psi = lambda j: g(j) - g(-j)
        for ell in range(1, m + 3):
            def U(j):
                return F(sum((ell-i)*psi(j+a*i) for i in range(ell)), ell)

            def E(j):
                return F(sum(psi(j+a*i) for i in range(1, ell+1)), ell)

            def plus(j):
                return (U(j) + U(a-j))/2

            def minus(j):
                return (g(j)-plus(j) + g(-j)-plus(-j))/2

            for j in range(m):
                assert U(j) - U(j+a) == psi(j) - E(j)
                assert plus(j) == plus(a-j) and minus(j) == minus(-j)
                assert g(j) - plus(j) - minus(j) == (E(j)-E(-j))/4
                count += 1
    print('Exact boundary identities and exponents passed.', count, 'tests')


def exact_products():
    # An arbitrary finite string with a one in each length-b window suffices.
    # Sample on a 2b-cycle with gaps < b and nontrivial cutoff factors.
    count = 0
    for b in (7, 12, 31):
        rho = [F((j*j+3*j+2) % 7, 8) for j in range(2*b)]
        for j in (0, b-1, b+1):
            rho[j] = F(1)

        def A(j):
            product = F(1)
            total = F(0)
            for k in range(b):
                product *= 1-rho[(j-k) % (2*b)]
                total += product
            assert product == 0
            return total

        def D0(j):
            return rho[(j+1) % (2*b)]*(1+A(j))

        def h(j):
            # Units of delta/b.
            return (A(-j)-A(j))/2

        for j in range(2*b):
            assert 1-A(j+1)+A(j) == D0(j)
            assert 1+h(j+1)-h(j) == (D0(j)+D0(-j-1))/2 >= 0
            count += 1
    print('Exact cutoff recurrence and odd symmetrization passed.', count, 'tests')


def flow(q, t, x):
    # Within one cell y=qx-floor(qx), d cot(pi*y)/dt = -2*pi.
    k = floor(q*x)
    y = q*x-k
    s = sin(pi*y)
    return (k + atan2(s, cos(pi*y)-2*pi*t*s)/pi)/q


def stretch(q, scale, x):
    # Unwrap arctan(scale*tan(pi*q*x)) one cell at a time.
    k = floor(q*x)
    y = q*x-k
    return (k + atan2(scale*sin(pi*y), cos(pi*y))/pi)/q


def trial(p, q, a, b):
    assert q*a-p*b == 1
    eta, delta = 0.1, 0.002
    tau = 1/(eta*b)**2 / (sqrt(1/q**2 + 1/(eta*b)**2) + 1/q)
    scale = sqrt((tau+2/q)/tau)
    xi = 1/(2*q)

    def M(t):
        return stretch(q, 1/scale, t)

    def Q(t, j=1):
        return flow(b, j*delta/b, t) + j*a/b

    def rho(t):
        r = b*abs(t-xi-round(t-xi))
        if r <= 1:
            return 1.
        if r >= 2:
            return 0.
        x, y = exp(-1/(2-r)), exp(-1/(r-1))
        return x/(x+y)

    @lru_cache(maxsize=128)
    def A(t):
        prod, acc = 1., 0.
        for j in range(b):
            prod *= 1-rho(Q(t, -j))
            acc += prod
            if prod == 0:
                break
        assert prod == 0
        return acc

    def h(t):
        return delta*(A(-t)-A(t))/(2*b)

    def H(t):
        return flow(b, h(t), t)

    def Z(t):
        return M(H(t))

    def close(x, y):
        assert abs(x-y) < 1e-9, (x,y)

    count = 0
    previous = None
    for i in range(5*b):
        t = (i+0.37)/(5*b)
        close(Q(-Q(t)), -t)
        close(Z(-t), -Z(t))
        close(stretch(q, scale, M(t)), t)
        close(A(Q(t)), (1-rho(Q(t)))*(1+A(t)))
        D = delta/b + h(Q(t))-h(t)
        assert D >= -1e-12
        close(H(Q(t)), flow(b, D, H(t)) + a/b)
        if rho(Q(t)) == rho(-t) == 0:
            close(D, 0.)
        if D > 1e-12:
            count += 1
            assert min(abs(H(t)-c-round(H(t)-c)) for c in (xi-p/q,-xi)) <= 4/b
        x = Z(t)
        assert previous is None or x > previous
        previous = x
        new, middle, old = Z(Q(t)), M(H(t)+a/b), flow(q, eta/q, x)+p/q
        assert new >= middle - 1e-10 and middle > old
        close(Z(Q(t,b))-a, Z(flow(b, delta, t)))
        d = abs(b*t-round(b*t))/b
        assert flow(b,delta,t)-t >= 8*exp(-2*pi*delta)*delta*b*d*d - 1e-12
    assert count > 0
    print(f'Numerical smooth step {p}/{q} to {a}/{b} passed.',
          count, 'active samples of', 5*b)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    exact_identities()
    exact_products()
    for data in ((1, 3, 16, 47), (1, 3, 50, 149), (2, 5, 79, 197),
                 (3, 8, 122, 325)):
        trial(*data)
