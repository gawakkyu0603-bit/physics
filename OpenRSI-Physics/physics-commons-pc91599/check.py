"""Exact checks for the sheet extension. Python 3 standard library only.

The band tests use polynomials, with no numerical sampling of maxima.
They do not check the compactness argument or infinite-time asymptotics.
"""
from fractions import Fraction as Q
from math import comb


def require(ok):
    if not ok:
        raise ArithmeticError("failed exact check")


def band(f, coeff):
    # For lo <= k <= hi, use k=(lo+hi*x)/(1+x), 0 <= x <= infinity.
    # Check all coefficients of (1+x)^n f(k), including the two endpoints.
    n = len(coeff)-1
    cuts = [Q(1, 2), Q(2, 3), Q(1), Q(2)]
    result = []
    for lo, hi in zip(cuts, cuts[1:]):
        p = [Q(0)]*(n+1)
        for i, c in enumerate(coeff):
            for j in range(i+1):
                for r in range(n-i+1):
                    p[j+r] += c*comb(i, j)*hi**j*lo**(i-j)*comb(n-i, r)
        # Equality at n+1 points identifies these degree <= n polynomials.
        for x in range(n+1):
            require(sum(c*x**i for i, c in enumerate(p))
                    == (1+x)**n*f((lo+hi*x)/(1+x)))
        require(min(p) > 0)
        result.append(str(min(p)))
    print("Positive transformed coefficient minima", ", ".join(result))


# Clear 12*k^3 and 16*(1+k)^2*(1+k^3), respectively, in section 3.
band(lambda k: 12*k**3*(1/k-Q(1, 4))-2*(1+k**3), [-2, 0, 12, -5])
band(lambda k: 5*(1+k)**2*(1+k**3)-4*(1+k+k**2)**2, [1, 2, -7, -3, 6, 5])

require(8*Q(832, 100)+Q(1, 128) < 67)
factor = Q(5, 16)/Q(1, 6)
cap = factor*(67+Q(1, 2))**2
# x=mu^2/E_0. Verify the completed square as a quadratic identity.
for x in map(Q, [0, 1, 67]):
    require(cap-factor*4*(Q(1, 2)+x)*(67-x)
            == factor*(67-Q(1, 2)-2*x)**2)
require(cap == Q(273375, 32) < 10000)
print("Energy estimate factor", factor, "and cap", cap)

# In (7) decrease gamma to at most 1 and take
# h=gamma/20, R=100/gamma, rho=gamma/50. Divide by gamma^2.
bracket = Q(32, 100**2)+Q(5, 50**2)+Q(5, 20**2)-Q(3, 4*20)
require(bracket < 0)
print("Window bracket divided by gamma squared", bracket)
print("All checks passed")
