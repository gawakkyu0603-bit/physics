"""Exact arithmetic for the explicit parameters in the PC-91098 recovery note.

Python 3.9+ standard library. This does not check the global obstacle inequality.
"""
from fractions import Fraction as Q


COEFFICIENTS = (
    52781095, 14336439, 9148922, 8609414, 6378938, 4925387, 4476532, 3879427,
    3251545, 2941206, 2672706, 2332126, 2099971, 1940114, 1735181, 1554132,
    1436305, 1304819, 1158239, 1052517, 974808, 900005, 814722, 669096,
    485734, 427456, 559326, 684660, 594066, 338892, 116842, 19043,
)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check():
    # Exact complex powers of h(i)=(-3+4i)/5.
    x, y = Q(1), Q(0)
    xi, slope = Q(0), Q(0)
    for j, n in enumerate(COEFFICIENTS, 1):
        require(n > 0, "coefficient sign")
        x, y = (-3*x-4*y)/5, (4*x-3*y)/5
        c = n*Q(99992, 10**12)
        xi += c*y
        slope += c*j
    require(len(COEFFICIENTS) == 32 and 3 < xi < 4 and slope < 75, "polynomial")
    print("xi =", xi)
    print("P'(1) =", slope)

    a, b = Q("3.2480502"), Q("3.2480503")
    lam = tau = Q(1, 10**8)
    T, C, M, L = 30000, 8, 2*10**9, 10**11
    sqrt_r = Q(1, 10**12)
    r, delta, eps = sqrt_r**2, Q(1, 10**72), Q(1, 10**62)
    d, eta = delta/2, Q(0)
    gain = lam/(192*L**2)
    require(0 < a < b < (1-delta)*(1-lam)*xi, "band")
    require(0 < lam < 1 and 0 < tau and 1 < T and tau*(1+T**2)/2 > a, "tail")
    require(C >= 2*xi and M >= max(2*(1+T**2), 8*C), "Poisson data")
    require(L > 2*T+4 and L**2-1 >= 2*M and lam*L**2 >= 3072*C*M, "annulus")
    require(0 < r < Q(1, 4) and 78*sqrt_r <= lam/4 and 5*sqrt_r <= lam/16, "nodes")
    require(0 < delta <= min(Q(1, 4), gain/4, r/(1280*L**4)), "shrinkage")
    require(0 < eps and (2*eps/r)**2 <= delta, "tilt")
    require((1-delta)*(1+gain) >= 1+delta, "outer domination")
    require((1+delta)*(1-2*delta) <= 1-d, "global type on K")
    require((1+delta)*lam/16 < (1-delta)*lam/2, "inner domination")
    require(0 <= eta and eta**2 < eps**2*(1-(1-d/2)**2)/4, "positivity")
    print("band, tail, Poisson, annulus, nodes, type and positivity margins: PASS")
    # Growth powers for G, g2 and F, in R and spatial frequency separately.
    G = (2+2, 2+2+4)
    g2 = (G[0]+4, G[1]+3)
    m = 15
    power = 2*g2[1]-2*m
    F = (g2[0]+2, m+2+4)
    require(power < -4 and F == (10, 21), "four-dimensional integrability")
    print("powers for G, g2, F =", G, g2, F, "squared tail exponent =", power)
    lower = a/(1+tau)
    require(lower > Q("3.24805"), "final strict inequality")
    print("a/(1+tau) =", lower, "> 3.24805")
    print("Scope: exact scalar checks only. Feasibility and analytic recovery are separate.")


if __name__ == "__main__":
    check()
