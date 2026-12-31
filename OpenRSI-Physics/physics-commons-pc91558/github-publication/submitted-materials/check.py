"""Independent exact enclosures for Section 4. Python 3.9+, standard library."""
from fractions import Fraction as F
from math import isqrt


def check(condition):
    if not condition:
        raise ArithmeticError("requested interval test failed")


def atan_unit(k, n=30):
    # Alternating series for atan(1/k), with n even.
    s = sum(F((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(n))
    return s, s + F(1, (2*n+1)*k**(2*n+1))


a, b = atan_unit(5)
c, d = atan_unit(239)
pi_lo, pi_hi = 16*a-4*d, 16*b-4*c  # Machin's identity


def elliptic(e, n=100):
    # T=2K(m), X=4E(m)-T, elliptic parameter m=(1+e)/2.
    # Coefficients A_j=(binom(2j,j)/4**j)**2 <= 1.
    m = (1+e)/2
    t = x = tp = F(0)
    term = F(1)
    for j in range(n):
        t += term
        x += term*(F(2, 1-2*j)-1)
        tp += j*term/(2*m)
        term *= m*F(2*j+1, 2*j+2)**2
    tail = m**n/(1-m)
    tp_tail = m**(n-1)*(n-(n-1)*m)/(2*(1-m)**2)
    # All omitted X terms are negative and individually at most 3 m**j in absolute value.
    check(x > 3*tail)
    return ((pi_lo*t, pi_hi*(t+tail)),
            (pi_lo*(x-3*tail), pi_hi*x),
            (pi_lo*tp, pi_hi*(tp+tp_tail)))


def vertical(e, n=32768, scale=10**14):
    # s=tan(theta/2) in [0,1], a=1+s², b=(1-s²)+e*(1+s²).
    # Integrands of Z and -Z' respectively:
    # 2 sqrt(2)(1-s²) a^(-3/2)b^(-1/2), sqrt(2)(1-s²) a^(-1/2)b^(-3/2).
    # For a,b >= .9, absolute first and second derivatives of a,b <= 2.
    # For p=1/2 or 3/2, the factors a^-p,b^-p have derivative bounds
    # (orders 0,1,2) of (2,4,30), by the chain rule. Leibniz then gives
    # an integrand second derivative bound of 3*(8+120+64+32)<1000.
    check(F(".46") < e < F(".47"))
    den = (2*n)**2
    q = e.denominator
    z = zp = 0
    for k in range(n):
        s2 = (2*k+1)**2
        a, c = den+s2, den-s2
        b = c*q+e.numerator*a
        norm = 2*(scale*c*den)**2*q
        z += isqrt((4*norm)//(a**3*b))
        zp += isqrt((norm*q*q)//(a*b**3))
    err = F(1000, 24*n*n)
    return tuple((F(s, n*scale)-err, F(s+n, n*scale)+err) for s in (z,zp))


def report(label, low, high, digits=8):
    # The exact tests below use rationals. Printed bounds are rounded outwards.
    h = 10**digits
    def fmt(k):
        return ("-" if k < 0 else "") + str(abs(k)//h)+"."+str(abs(k)%h).zfill(digits)
    check(low <= high)
    print(label, fmt(low*h//1), fmt(-((-high*h)//1)))


def main():
    lo, hi = F(".4623660"), F(".4623661")
    (tl, _), (_, xh), (tpl, _) = elliptic(lo)
    (_, th), (xl, _), (_, tph) = elliptic(hi)
    (_, zh), (_, mh) = vertical(lo)
    (zl, _), (ml, _) = vertical(hi)
    gl = 2*elliptic(lo)[1][0]-zh
    gh = 2*elliptic(hi)[1][1]-zl
    check(gl > 0 > gh)
    print("g(lo)>0>g(hi)")
    # T,T' increase, X decreases, -Z' decreases on this interval.
    xpl, xph = -th/2-hi*tph, -tl/2-lo*tpl
    cl, ch = -2*xph-mh, -2*xpl-ml
    check(cl + xpl > 0)
    jl, jh = xl/2+lo*(cl+xpl), xh/2+hi*(ch+xph)
    check(jl > 0)
    rl, rh = lo*cl/jh, hi*ch/jl
    kl, kh = cl/jh, ch/jl
    for key, low, high in (("e",lo,hi),("T",tl,th),("T'",tpl,tph),
                           ("X'",xpl,xph),("C",cl,ch),("J",jl,jh),
                           ("rho",rl,rh),("kappa",kl,kh)):
        report(key,low,high)
    check(F(".4623") < lo < hi < F(".4624"))
    check(F("1.724") < rl < rh < F("1.725"))
    check(F("5.227") < cl < ch < F("5.228"))
    check(F("-2.892") < xpl < xph < F("-2.890"))
    check(kl > F("3.7") and 2*lo > F(".96")**2 and rh**2 < 3)
    check((3*pi_hi/4)**2 < 6**2*2*lo**3)
    # Bound the terms of (11) from the looser printed inequalities.
    bracket = (3-F("1.724"))*F("5.228") - (4-F("1.725"))*F("2.890")
    check(0 < F(3,2)*F("1.725")*bracket < F(".3"))
    check(2*F(".4624") < F(".925"))
    check(8*F(".96")**3*F("3.7")/4 > F("6.5"))
    print("J*q/mu >", F("6.5")-F(".3")-6*F(".925"))


if __name__ == "__main__":
    main()

