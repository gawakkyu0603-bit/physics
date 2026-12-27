"""Check the absolute constant in the large-d expansion. Python-flint 0.9.0."""
import flint
from flint import acb, arb, ctx

ctx.prec = 240
pi = arb.pi()
L = arb(2).log()


def residual(u, analytic):
    b = u*u
    nu = b / (1 + (1+2*b).sqrt(analytic=analytic))
    A = 1 + nu/2
    B = (1+nu)/2
    if not (A.real > 0 and B.real > 0):
        return acb("nan")
    # The beta integral gives |g| <= 2 |B| for Re(nu)>=0.
    # This avoids loss of correlation on large complex boxes.
    if analytic and nu.real >= 0:
        radius = arb(0, (4*abs(B)**2).upper())
        g2 = acb(radius, radius)
    else:
        g2 = pi*((A.lgamma() - B.lgamma())*2).exp()
    return 16*(g2-1-b*L)/(b*b)


def enclose(k, n):
    middle = arb(0)
    for j in range(-k, n):
        lo = arb(2)**j
        mid = acb.integral(residual, lo, lo*2, abs_tol=arb(2)**-70,
                           rel_tol=arb(2)**-70)
        if not mid.is_finite() or not mid.imag.contains(0):
            raise ArithmeticError((j, mid))
        middle += mid.real
    small = arb(-16, 16)*arb(2)**-k
    large = arb(-8, 8)*L*arb(2)**-n
    coeff = (small+middle+large)/(pi*arb(2).sqrt())
    return coeff, coeff/2


if __name__ == "__main__":
    print("python-flint", flint.__version__, "precision", ctx.prec)
    ratio, gap = enclose(46, 46)
    print("d^(-3/2) coefficient in R0 / DeltaR", ratio)
    print("constant term in R0 - DeltaR", gap)
    if not (arb("-1.1005392007511") < gap < arb("-1.1005392007507")
            and abs(ratio + arb("2.2010784015019")) < arb("1e-13")):
        raise ArithmeticError(gap)
