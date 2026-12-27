"""Diagnostic tests of the ice-line phase law. Python 3.10+, standard library.

These finite computations are separate from the asymptotic proof.
Run with python -I check.py from this directory.
"""
from decimal import Decimal as Dec, localcontext
from math import asin, cos, exp, fsum, log, pi, sin, sqrt
from fractions import Fraction


def moments():
    """Check the flux identity in section 4 by independent exact integration."""
    p, q = [1], [0, 1]
    cases = 0
    for j in range(2, 41):
        a = [0] + [(2*j-1)*Fraction(t, j) for t in q]
        for i, t in enumerate(p):
            a[i] -= Fraction(j-1, j)*t
        p, q = q, a
        if j == 2 or j % 2:
            continue
        lam = j*(j+1)
        for x in map(Fraction, ("1/100", "1/4", "2/3", "-1/5")):
            P = sum(t*x**i for i, t in enumerate(a))
            P1 = sum(i*t*x**(i-1) for i, t in enumerate(a) if i)
            Q = sum(t*(x**(i+1)/(i+1)-x**(i+3)/(2*i+6))
                    for i, t in enumerate(a))
            assert Q == (1-x*x)*(-(1-x*x/2-Fraction(5, lam))*P1-x*P)/(lam-6)
            cases += 1
    print("Exact moment checks", cases)


def continuum(d):
    """High-precision center via the positive hypergeometric series.

    Inputs and derivatives here use x = sine of latitude.
    The normalization of the homogeneous solutions cancels.
    """
    def regular(x, sign):
        # sign = -1 for R, +1 for B
        z = (1+sign*x)/2
        mass = 1/(d*d)
        term, val, slope = Dec(1), Dec(1), Dec(0)
        for n in range(1, 20000):
            term *= z*(n*(n-1)+mass)/(n*n)
            val += term
            slope += n*term
            if term < val*Dec("1e-42"):
                break
        else:
            raise ArithmeticError("series limit")
        slope *= sign/(2*z)
        return val, slope, (2*x*slope+val*mass)/(1-x*x)

    def edge(x):
        R, R1, R2 = regular(x, -1)
        B, B1, B2 = regular(x, 1)
        S = 1-x*x/2
        scale = 1+6*d*d
        U, U1, U2 = (S+5*d*d)/scale, -x/scale, -1/scale
        W = d*d*(1-x*x)*(B1*R-B*R1)
        D = d*d*(1-x*x)*(R*U1-R1*U)/W
        D1, D2 = -R*S/W, (x*R-R1*S)/W
        F1 = U1-((B1+R1)*D+(B+R)*D1)/2
        F2 = U2-((B2+R2)*D+2*(B1+R1)*D1+(B+R)*D2)/2
        return F1, F2

    with localcontext() as ctx:
        ctx.prec = 52
        d = Dec(str(d))
        y = -d.ln()
        for _ in range(10):
            h = 2*y+((3*d*d/2)*(y-Dec("0.5"))).ln()
            y -= h/(2+1/(y-Dec("0.5")))
        x = d*y
        for _ in range(10):
            f, g = edge(x)
            if abs(f) < Dec("1e-29"):
                break
            x -= f/g
        assert abs(f) < Dec("1e-29") and g < 0
        return asin(float(x)), float(x*f-(1-x*x)*g), float(y)


def truncated(d, u, N):
    """Direct finite recurrence for F_N' and F_N'' in angular units."""
    x = sin(u)
    p = 1-x*x
    S = 1-.5*x*x
    def modes():
        # U/2 plus the j = 0 term for the water belt
        yield -.5*x/(1+6*d*d)+.5*S, -.5/(1+6*d*d)-.5*x
        P0, P = 1., x
        for j in range(2, 2*N+1):
            P0, P = P, ((2*j-1)*x*P-(j-1)*P0)/j
            if j % 2:
                continue
            lam = j*(j+1)
            P1 = j*(P0-x*P)/p
            P2 = (2*x*P1-lam*P)/p
            if j == 2:
                I = -x/2+7*x**3/12-3*x**5/20
            else:
                I = p*(-(S-5/lam)*P1-x*P)/(lam-6)
            wt = (j+.5)/(1+d*d*lam)
            yield wt*(P1*I+S*P*P), wt*(P2*I+3*S*P*P1-x*P*P)

    F1 = fsum(v[0] for v in modes())
    F2 = fsum(v[1] for v in modes())
    return cos(u)*F1, p*F2-x*F1


def phases():
    print(" d       N      epsilon         K      scaled center, curvature,"
          " first and second derivative errors")
    for d in (.02, .01, .005, .0025):
        eps, K, y = continuum(d)
        B = 1/(3*pi*d**3*y*y)
        assert abs(exp(-2*y)/(1.5*d*d*(y-.5))-1) < 1e-13
        N = round(B)
        q = B/N
        errors = []
        for z in (-.4, 0., .7):
            f, g = truncated(d, eps+z/(4*N), N)
            angle = (4*N+3)*eps+z
            errors.append((abs(4*N*f/K+z-q*sin(angle))/eps,
                           abs(g/K+1-q*cos(angle))/eps))
        a, b = [max(v) for v in zip(*errors)]
        c, e = abs(eps/d-y)/d, abs(K-1.5*eps/d)/d
        print(f"{d:6.4f} {N:7d} {eps:.10f} {K:.7f}   "
              f"{c:.7g} {e:.7g} {a:.7g} {b:.7g}")
        assert max(c, e, a, b) < 3


def lattice():
    """Test section 7 in its leading model B = C r^3 log r.

    Avoid phase loss for large r by reducing modulo the integer part
    before multiplication. This is an arithmetic example only.
    """
    C = 8/(3*pi**4)
    c = 2*sqrt(2)/3
    errors = []
    for p in (10**3, 10**5, 10**7):
        worst = 0.
        for D in (0., .1, 1., 1.9, 2.):
            beta = .75-D/4
            delta = beta/(C*p*p*log(p))
            r = p+delta
            eps = pi/(2*r)
            B = C*r**3*log(r)
            s = (D/c)**(2/3)
            j = round(B/(1+(s+.5)*eps**(2/3))/p)
            N = j*p
            t = 4*(.75-j*delta)
            a = (B/N-1)/eps**(2/3)
            assert abs(t) < c*a**1.5
            worst = max(worst, abs(t-D), abs(a-s-.5))
        errors.append(worst)
        print("Lattice model p", p, "maximum parameter error", format(worst, ".7g"))
    assert errors[0] > errors[1] > errors[2] and errors[-1] < .001


if __name__ == "__main__":
    moments()
    phases()
    lattice()
