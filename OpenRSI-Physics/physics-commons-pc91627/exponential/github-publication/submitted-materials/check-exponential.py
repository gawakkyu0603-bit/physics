# SPDX-License-Identifier: Apache-2.0
"""Rational checks for the diamond persistence proof, Python 3.9+.

Run python -I -B check-exponential.py. Only standard-library integers and
fractions are used. The analytic estimates and the final choice of a
sufficiently large s_0 are in exponential.md.
"""
from fractions import Fraction as F


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def main():
    # Enclose p by testing the increasing defining polynomial.
    pl, ph = F(61803, 100000), F(61804, 100000)
    require(pl*pl+pl < 1 < ph*ph+ph, "fixed point")
    bl, bh = 1-ph, 1-pl
    zl, zh = 4*bl, 4*bh
    require(F(3, 2) < zl and zh < F(153, 100), "zeta")
    require(zh**13 < 2**8 and zl**5 > 2**3, "13/8 < r < 5/3")
    print("Fixed point and gate exponent bounds passed.")

    # Endpoints in the sharp one-sided gate inequality, strength-cuts.md.
    x = F(9, 40)
    low = pl*(1+x*x)-4*bh*x
    high = ph*(1+x*x)-4*bl*x
    deriv = low-4*ph*x*(1+x)*bh-3*x*x*bh*bh
    require(deriv > F(2, 100), "small-ratio gate derivative")
    ratio = high**2/(8*pl*x*(1+x)*(1-x)**2)
    require(ratio < F(115, 1000) < zl*F(5, 8)/8, "large-ratio gate bound")
    print("Both scalar branches of the one-sided gate inequality passed.")

    # Constants for the centered recursion, exponential.md section 6.
    eps, chi = F(1, 10**7), F(1, 10**4)
    c, w, lam = F(501, 1000), F(146, 1000), F(585, 1000)
    d = 2*eps
    # Divide the gate bound by 2^(-1/r) = 1/zeta. Since r < 2,
    # (2c)^(1/r) >= sqrt(2c).
    factor = 1+(16*zh+1)*d/(bl-d)
    require(factor < F(10001, 10000) and F(10001, 10000)**2 < 2*c,
            "gate increment")
    require((bh+3*d)**2+11*d < w and 4*w < lam < 1, "variance bound")
    cb_min = F(58, 100)
    require(zh**5 * cb_min**4 < 1 and w < cb_min**2 and c < cb_min,
            "marked-terminal weights")
    # gamma = c*lam^(-r/2), with 0 < r/2 < 5/6.
    gamma_max = F(4, 5)
    require(c > F(1, 2) and c**6 < gamma_max**6*lam**5, "gamma")
    require((4*gamma_max-1)/(1-c/cb_min) < 25, "large weight case")
    require(4+25*2 <= 54 and 26 < 2**(300-5*54), "small weight case")
    print("Centered gate, variance, marking and moment estimates passed.")

    # a = 6/5 and kappa = 3/8. Reduce the power comparisons to
    # zeta^16 < 4^5 and (4c)^48 lam^65 (101/100)^128 < 1.
    require(zh**16 < 4**5, "growth of the integer iteration")
    require((4*c)**48*lam**65*F(101, 100)**128 < 1, "tail gain")
    require(20*chi == F(1, 500) and 2 < F(101, 100)**500, "threshold loss")
    require(F(1, 256)/cb_min**2 < F(1, 32), "marked weight budget")
    print("Variable-threshold tail inequalities passed.")

    # c2 = zeta^(-alpha)/128 = zeta^2/512. For all h >= 0 use
    # (11/10)^h >= 1 + h/10 + h(h-1)/200 >= (h+1)^2/1000.
    require(zl > F(11, 10)**4, "spatial growth")
    require(min(1000-1, 100-5-2, 5-1) > 0, "binomial comparison")
    D = 10000
    c2_lo = F(1, 512)
    c3_lo = F(1, 256*3**300)  # theta = exp(-300) > 3^(-300)
    c7 = eps/32
    c5_lo = c2_lo/16
    c9_lo = c2_lo*c7**3*(c3_lo/32)/2000
    gain = F(11, 10)**D/(1+D)**2
    require(min(c5_lo/2, c9_lo)*gain > 10, "both induction gains")
    print("Both descendant gains exceed 10 for D = 10000.")

    a, nu, reserve = F(6, 5), F(1, 10), F(1, 100)
    require(a-1-nu > 0 and nu*(a-1) > reserve > 2*chi, "uniform slack")
    print("The three uniform power margins are positive.")
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
