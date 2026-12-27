"""Exact rational enclosures of the constants for PC-91127.

Run with Python 3.10 or later. Only the standard library is needed.
The proof of the approximation threshold is analytic, in proof.md.
"""
from fractions import Fraction as F


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def atan_bounds(q, terms=40):
    # For even terms the partial sum is below atan(1/q).
    check(terms % 2 == 0, "alternation")
    a = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(terms))
    return a, a+F(1, (2*terms+1)*q**(2*terms+1))


def constants():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    m = 45
    log_lo = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(m))
    log_hi = log_lo + F(2, (2*m+1)*3**(2*m+1))*F(9, 8)
    return pi_lo, pi_hi, log_lo, log_hi


def normalized_tau(h, m=48):
    # tau(h)/(pi*h/2), including the first m terms.
    check(0 < h < 1, "parameter")
    s, t = F(0), F(1)
    for j in range(m):
        s += t
        t *= h*h*F((4*j+1)*(4*j+3)*(2*j+1), 16*(j+1)**2*(2*j+3))
    return s, s + t/(1-h*h)


def sinh_bounds(x, m=34):
    # Terms x^(2j+1)/(2j+1)! have decreasing successive ratios.
    check(x > 0, "sinh input")
    s, t = F(0), x
    for j in range(m):
        s += t
        t *= x*x/((2*j+2)*(2*j+3))
    ratio = x*x/((2*m+2)*(2*m+3))
    check(ratio < 1, "sinh tail")
    return s, s+t/(1-ratio)


def main():
    p, P, l, L = constants()
    a, b = F("0.435744126502623246867268"), F("0.435744126502623246867269")
    check(P*a*normalized_tau(a)[1]/2 < l, "eta lower")
    check(p*b*normalized_tau(b)[0]/2 > L, "eta upper")

    y, Y = F("1.3146292600769106952998"), F("1.3146292600769106953000")
    check(1 < y < Y, "root interval")
    check((y*y-1)**2*(y*y+4) < 16*a*a, "root lower")
    check((Y*Y-1)**2*(Y*Y+4) > 16*b*b, "root upper")

    lo, hi = F("0.08459146592637892455"), F("0.08459146592637892456")
    check(lo < 2*Y/sinh_bounds(P*Y)[1], "limit lower")
    check(2*y/sinh_bounds(p*y)[0] < hi, "limit upper")
    print("0.435744126502623246867268 < eta < 0.435744126502623246867269")
    print("1.3146292600769106952998 < y < 1.3146292600769106953000")
    print("0.08459146592637892455 < limit < 0.08459146592637892456")


if __name__ == "__main__":
    main()
