"""Check the finite inequalities exactly, then test the arc formulas numerically."""

from fractions import Fraction as Q
from math import acos, asin, cos, isqrt, pi, sin, sqrt
import sys


def root(q, upper=False):
    """Outward bound on a square root, using rational arithmetic."""
    q = Q(q)
    scale = 10**10
    r = isqrt((q.numerator * scale**2) // q.denominator)
    assert Q(r, scale)**2 <= q < Q(r + 1, scale)**2
    return Q(r + int(upper), scale)


def a_lower(x):
    return Q("3.14") * (x + 2) / root(2 + 7*x/4, True)


def b_upper(x):
    return 8 / (3 * root((x - 1)*(x + 2)))


def R_upper(x):
    return root((x - 1)*(x + 3), True)


def g_lower(x):
    return x/root(2 + 7*x/4, True) - 1/root(x + 2) - 1/root(2*x + 2)


def positive(label, value):
    assert value > 0, (label, value)
    scaled = (10**6 * value) // 1
    print(f"{label}: margin >= {scaled}/1000000")


def exact():
    print("Rational endpoint inequalities, pi > 3.14")
    positive("a(1)/2 - sqrt(5)", a_lower(Q(1))/2 - root(5, True))
    endpoints = "2 3 4 4.9 5.3 5.5 5.7".split()
    margins = ".55 .40 .10 .17 .16 .05".split()
    for l, r, m in zip(endpoints[:-1], endpoints[1:], margins, strict=True):
        diff = a_lower(Q(l)) - b_upper(Q(l)) - R_upper(Q(r))
        positive(f"a({l}) - b({l}) - R({r}) - {m}", diff - Q(m))
    x = Q("5.7")
    positive("g(5.7) - 1", g_lower(x) - 1)
    positive("3a(5.7)/2 - b(5.7) - R(8)",
             3*a_lower(x)/2 - b_upper(x) - R_upper(Q(8)))
    positive("g(8) - 4/3", g_lower(Q(8)) - Q(4, 3))


def finite():
    print("Finite-size estimates, 3.14 < pi < 22/7")
    positive("3a(8)/2 - b(8) - R(10)",
             3*a_lower(Q(8))/2 - b_upper(Q(8)) - R_upper(Q(10)))
    positive("g(10) - 5/3", g_lower(Q(10)) - Q(5, 3))
    lower, upper = Q("5.7"), Q("6.2")
    den = 2+2*upper
    bonus = 3*Q("3.14")*(lower+4)*lower**2/(128*den**2*root(den, True))
    positive("Jensen correction - 0.029", bonus - Q(".029"))
    xs = list(map(Q, "5.7 5.85 6 6.1 6.15 6.17 6.18".split()))
    for l,r in zip(xs[:-1], xs[1:], strict=True):
        val = Q("3.14")*(l/root(2+7*l/4, True)+2/root(2+3*r/2, True))
        positive(f"chord gap on [{l}, {r}]",
                 val + Q(".029")-b_upper(l)-R_upper(r))
    positive("g(6.5) - 7/6", g_lower(Q("6.5")) - Q(7, 6))
    lower_cost = 2*Q("3.14")*g_lower(Q("6.18"))+8/(3*root(Q("6.5")*Q("8.5"), True))
    positive("reversal lower estimate - 22/3", lower_cost - Q(22, 3))


def integral(fun, a, b, steps=768):
    dx = (b-a)/steps
    return dx/3 * (fun(a) + fun(b) +
                   sum((2 + 2*(j % 2))*fun(a+j*dx) for j in range(1, steps)))


def shoot(h, eps, mu):
    """Compare phase integrals with the Cartesian initial-value problem."""
    assert h in (4, 6) and (h == 6 or mu == 0)
    K = 1 + sqrt(eps)
    c = 1 + mu - eps
    u2 = K**2 / c

    def phase(y, j):
        t0 = asin(sqrt(u2/y))

        def fun(t):
            z = y*sin(t)**2
            return (z + j) / sqrt(2 + y + z)

        return h*integral(fun, 0, pi/2) - 2*integral(fun, 0, t0)

    def res(y):
        return sqrt(c*(y - u2)*(y + u2 + 2)) - phase(y, 1)

    lo, hi = u2, 100.0
    assert res(lo) < 0 < res(hi)
    for _ in range(56):
        y = (lo+hi)/2
        if res(y) < 0:
            lo = y
        else:
            hi = y
    y = (lo+hi)/2
    f = c*(1+y)
    alpha = acos((K*K+c)/f)
    length = (phase(y, 1) - phase(y, -1)) / sqrt(c)
    expected_cost = 2*sqrt(c)*phase(y, -1) + mu*length

    def rhs(w):
        x, z, theta, k, v, p = w
        return cos(theta), sin(theta), k, v, -k*(k*k+c)/2, k*k-1+eps

    def add(w, d, step):
        return tuple(a + step*b for a, b in zip(w, d))

    w = (-sin(alpha), -cos(alpha), -alpha, K, f*sin(alpha)/2, 0)
    steps = 4096
    ds = length/steps
    for _ in range(steps):
        a = rhs(w)
        b = rhs(add(w, a, ds/2))
        d = rhs(add(w, b, ds/2))
        e = rhs(add(w, d, ds))
        w = add(w, (i+2*j+2*k+l for i, j, k, l in zip(a, b, d, e)), ds/6)

    sigma = 1 if h == 6 else -1
    target = (sin(alpha), -sigma*cos(alpha), sigma*alpha,
              sigma*K, -sigma*f*sin(alpha)/2, expected_cost)
    error = max(abs(i-j) for i, j in zip(w, target))
    print(f"h={h}, eps={eps:g}, mu={mu:g}: y={y:.9f}, P={w[-1]:.9f}, "
          f"delta={length-w[2]-alpha:.9f}, max error={error:.2e}")
    assert error < 1e-7


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("Python", sys.version.split()[0])
    exact()
    finite()
    print("Numerical phase and Cartesian checks only")
    for penalty in (0, 0.0001):
        shoot(4, penalty, 0)
        shoot(6, penalty, 0)
        shoot(6, penalty, 120)
    print("Checks passed.")
