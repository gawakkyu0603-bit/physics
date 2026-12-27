"""Checks accompanying the PC-91097 partial reduction. Run with Python 3 and SciPy."""
from fractions import Fraction as Q
from math import exp, expm1, log1p, isclose
from itertools import product
from scipy.integrate import quad


def triangle_checks():
    """Check the area corrections by exact trapezoid integration on all breakpoints."""
    # L=1 follows by horizontal scaling. The displaced line is y=x+eps.
    for low, fixed, touching, sign in product((False, True), repeat=4):
        eps = (1 if sign else -1) * Q(1, 32)
        y = (0 if low else 1) if touching or fixed else Q(1, 2)

        def value(x, shift):
            move = y + x + shift
            other = y if fixed else y - x
            joined = max(move, other) if low else min(move, other)
            return min(Q(1), max(Q(0), joined))

        pts = sorted(set([-abs(eps), Q(0), -eps / 2, -eps, abs(eps)]))
        area = Q(0)
        for a, b in zip(pts, pts[1:]):
            height = sum(value(x, eps) - value(x, 0) for x in (a, b)) / 2
            if (a+b > 0) == low:
                height -= eps
            area += (b-a)*height
        full = fixed or (touching and (sign != low))
        expected = (1 if low else -1)*eps**2/(2 if full else 4)
        if area != expected:
            raise AssertionError((low, fixed, touching, sign, area, expected))
    print("PASS exact contact triangles (16 configurations with repeated plateau cases)")

    # At a valley on the zero cap shift both lines. Integral of new V minus
    # old V, subtracting the two first-order changes away from the contact.
    for d, a in product(map(Q, range(-3, 4)), repeat=2):
        def shifted(x):
            return max(d-x, a+x, Q(0))
        pts = sorted(set([Q(-4), d, -a, (d-a)/2, Q(0), Q(4)]))
        area = sum((b-l)*(shifted(l)+shifted(b))/2
                   for l, b in zip(pts, pts[1:])) - 16 - 4*(d+a)
        expected = (d-a)**2/4 if d+a >= 0 else (d*d+a*a)/2
        if area != expected or area > (d*d+a*a)/2:
            raise AssertionError((d, a, area, expected))
    print("PASS exact two-line displacements at a zero valley (49 configurations)")


def thermal_checks():
    """Compare equation (2) with a numerical derivative of the moving-window mean."""
    n = 0
    minimum = float("inf")
    for r, s, length, (p, q) in product(
        (0.35, 0.65, 0.9), (0., 0.4, 2., 5.), (0.3, 1.2),
        ((0., 1.), (0., 0.7), (0.2, 0.9), (0.4, 1.)),
    ):
        L = (q-p)/length

        def data(y, h):
            x = s+y+h
            if x == 0:
                return (0., 0., 0.)
            H, C = 1/expm1(x), 1/expm1(x/r)
            w = x**3*(H-C)
            v = p+L*y
            occupation = (1-v)*H+v*C
            P = r*(log1p(1/occupation)/x-1)
            Pv = r*(H-C)/(x*occupation*(1+occupation))
            return w, w*P, w*Pv

        def integ(index, h):
            return quad(lambda y: data(y,h)[index], 0., length,
                        epsabs=2e-13, epsrel=3e-12, limit=200)[0]

        def price(h):
            return integ(1, h)/integ(0, h)

        M = integ(0, 0.)
        mean = price(0.)
        left = data(0., 0.)
        right = data(length, 0.)
        variation = integ(2, 0.) + (
            left[1]-right[1]-mean*(left[0]-right[0]))/L
        h = 0.0002
        derivative = (-25*mean+48*price(h)-36*price(2*h)
                      +16*price(3*h)-3*price(4*h))/(12*h)
        if variation <= 0 or not isclose(variation, -M*derivative/L,
                                         rel_tol=2e-6, abs_tol=3e-10):
            raise AssertionError((r,s,length,p,q,variation,-M*derivative/L))
        minimum = min(minimum, variation)
        n += 1
    print(f"PASS numerical moving-window checks ({n} cases, min variation {minimum:.5g})")


def descending_checks():
    n = 0
    for r, L in product((0.2, 0.55, 0.9), (0.3, 1., 3.)):
        def thermal(x, y):
            H = 1/expm1(x)
            C = 1/expm1(x/r)
            m = (1-y)*H+y*C
            return (x**3*(H-C), r*(log1p(1/m)/x-1),
                    r*(H-C)/(x*m*(1+m)))
        lam = quad(lambda t: exp(t/L)*r*(1/(1-(1-r)*t)-1),
                   0, 1)[0]/(L*expm1(1/L))
        if not 0 < lam < 1-r:
            raise AssertionError(("Lambda", r, L, lam))
        for fraction, end in product((0.25, 0.75, 1.), (0.3, 0.8, 1.)):
            c = fraction/L
            z = end*c
            def f(x):
                return thermal(x, L*(c-x))
            M = quad(lambda x: f(x)[0], 0, z)[0]
            mean = quad(lambda x: f(x)[0]*f(x)[1], 0, z)[0]/M
            G = f(z)[0]*(mean-f(z)[1])
            raw = L*quad(lambda x: f(x)[0]*f(x)[2], 0, z)[0]
            if not raw > end*G > 0:
                raise AssertionError((r, L, c, z, raw, end*G))
            if end == 1 and mean > lam+1e-8:
                raise AssertionError(("terminal mean", r, L, c, mean, lam))
            n += 1
    print(f"PASS numerical descending-ramp scaling checks ({n} cases)")


if __name__ == "__main__":
    triangle_checks()
    thermal_checks()
    descending_checks()
    print("These tests do not decide the remaining initial descent case.")

# Additional diagnostics for Parts III and IV
"""Numerical diagnostics for largeL.md and endpointL.md, using Python 3 and SciPy."""
from decimal import Decimal as D, localcontext

from scipy.special import roots_legendre


def gauss_rule(n):
    x, w = roots_legendre(n)
    return [(D(str((a+1)/2)), D(str(b/2))) for a, b in zip(x, w)]


def price(y, d, r, rule):
    # Use the original occupation and the logarithmic marginal, avoiding
    # the asymptotic expansions whose coefficients are being checked.
    mass = gain = D(0)
    for t, weight in rule:
        x = y-d*t
        H = 1/((x.exp())-1)
        C = 1/((x/r).exp()-1)
        n = (1-t)*H+t*C
        P = r*((1+1/n).ln()/x-1)
        w = x**3*(H-C)
        mass += weight*w
        gain += weight*w*P
    return gain/mass


def first_order(y, d, delta):
    coth = (y.exp()+1)/(y.exp()-1)
    return D(1)/2 - d*(4/y-coth)/12 - delta*y*coth/12


def jets(fun, x):
    h = D("0.0001")
    low, mid, high = fun(x-h), fun(x), fun(x+h)
    return mid, (high-low)/(2*h), (low-2*mid+high)/h**2


def equal_temperature():
    rule = gauss_rule(24)
    count = 0
    for y in map(D, ["0.8", "2", "4", "7"]):
        for ratio in map(D, ["0.2", "1", "5"]):
            errors = []
            for delta in map(D, ["0.001", "0.00025"]):
                d = delta*ratio
                ref = jets(lambda x: first_order(x, d, delta), y)
                val = jets(lambda x: price(x, d, 1-delta, rule)/delta, y)
                errors.append(max(abs(a-b) for a, b in zip(val, ref)))
                if val[2] >= 0:
                    raise AssertionError(("window concavity", y, ratio, delta))
                count += 1
            if not D(14) < errors[0]/errors[1] < D(18):
                raise AssertionError(("C2 expansion", y, ratio, errors))
    print("PASS nearly equal temperatures,", count, "window value/derivative triples")


def cold():
    # At fixed C = 1+epsilon, approach the transition C = 1 from above.
    # Here R_d'(C)/r tends to 3/2 along this path. Equation (5) needs
    # only the one-sided lower bound from Fatou for an arbitrary path.
    rule = gauss_rule(160)
    observed = []
    for r in map(D, ["0.01", "0.001", "0.0001"]):
        d = 2*r
        C = 1+r*r
        h = r*r/4
        slope = (price(d*(C+h), d, r, rule)-price(d*(C-h), d, r, rule))/(2*h*r)
        observed.append(float(slope))
    if not all(x > 0 for x in observed) or abs(observed[-1]-1.5) > 0.02:
        raise AssertionError(("cold derivative", observed))
    print("PASS cold transition slopes", [round(x, 6) for x in observed])


def near_origin():
    rule = gauss_rule(48)
    count = 0
    for r in map(D, ["0.2", "0.6", "0.9"]):
        d = D("0.0002")

        def mean(C):
            if C >= 1:
                return price(d*C, d, r, rule)
            # t in the original full-height variable ranges only up to C.
            return price(d*C, d, r, [(C*t, wt) for t, wt in rule])

        for C in map(D, ["0.01", "0.5", "1", "1.2", "4"]):
            h = D("0.000001")
            left = (mean(C)-mean(C-h))/h
            right = (mean(C+h)-mean(C))/h
            if min(left, right) <= 0 or abs(left/right-1) > D("0.0001"):
                raise AssertionError(("origin derivative", r, C, left, right))
            count += 1
    print("PASS origin scaled-ramp one-sided derivatives at", count, "points")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        equal_temperature()
        cold()
        near_origin()
    print("Fixed quadratures are diagnostics and provide no numerical slope threshold.")
