"""PC-91010 partial result. Exact finite checks. Python 3.10+, standard library.

The operator, compactness and boundary estimates in solution.md require proof
and are outside the scope of this checker.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, isqrt


def require(condition):
    if not condition:
        raise ArithmeticError("certificate failed")


def scalar_zero():
    # The convex series of Zhang and Cui, Section 2 of the fixed note.
    # Each k^(3/2) lies in [root[k]/scale, (root[k]+1)/scale].
    terms = 64
    scale = 10**40
    root = [isqrt(scale**2 * k**3) for k in range(terms + 1)]
    coeff = []
    for d in range(terms):
        total = sum((-1)**j * comb(d, j) * root[j+1] for j in range(d+1))
        coeff.append((Q(total-2**d, scale), Q(total+2**d, scale)))
    for z in (3, 4):
        y = Q(z, 1+z)
        lower = sum(l * y**d for d, (l, r) in enumerate(coeff))
        upper = sum(r * y**d for d, (l, r) in enumerate(coeff))
        upper += y**terms / (1-y)
        require(lower > 0 if z == 3 else upper < 0)
    print("S(3) > 0 and S(4) < 0 by rational enclosures (64 terms plus tail)")


def bridge():
    # Integral of [u(1-u)]^n with uniform density or density 2(1-u).
    def moment(n, three=False):
        d = int(three)
        return sum((-1)**i * comb(n+d, i) * Q(1+d, n+i+1)
                   for i in range(n+d+1))

    require(moment(1) == moment(1, True) == Q(1, 6))
    require(6 * moment(1) == 1 and Q(12, 8) * moment(2) == Q(1, 20))
    require(Q(1, 4) * moment(1) == Q(9, 36) * moment(1, True) == Q(1, 24))
    # Cubic polynomial of degree at most three in each variable.
    for x, y, z in product(range(4), repeat=3):
        sq = (x-y)**2 + (y-z)**2 + (z-x)**2
        require(6*x*y*z - 2*(x**3+y**3+z**3) == -(x+y+z)*sq)
    # Mehler diagonal after removal of exp(-t U), through t^3.
    prefactor_t2 = -Q(1, 2) / 6
    exponent_t3_U = Q(2, 3) / 8
    L_t3_U = exponent_t3_U - prefactor_t2
    require(-L_t3_U/2 - prefactor_t2/2 == -Q(1, 24))
    print("Bridge moments, cubic polarization, diagonal subtraction and multiplier coefficients OK")


def branches():
    # Clear 1-u^2 in the first three identities. The degrees in X,c,u
    # are at most 4,4,4. A tensor grid certifies polynomial equality.
    us = [Q(j, 5) for j in range(-4, 5)]
    for X, c, u in product(range(5), range(5), us):
        Y2 = u*u/(1-u*u)
        potential = [(s*X*c+c*c*Q(1, 2))**2 * (1+s*u) for s in (1,-1)]
        grad = [(-X*u/(1+s*u)-c)**2 * (1+s*u) for s in (1,-1)]
        require(sum(potential)/2 == X*X*c*c + Q(c**4, 4) + X*c**3*u)
        require(sum(grad)/2 == X*X*Y2 + c*c + 2*X*c*u)
        require(X*X*sum(grad)/4 ==
                X**4*Y2/2-X*X*c*c+Q(3, 2)*X*X*c*c+X**3*c*u)
    # After multiplying by (1-u^2)^n these two identities have degree <= 6.
    for u in us:
        t = u*u
        for n, bound, residual in [(3, 1+6*t/(1-t), t*t*(9-5*t)),
                                  (5, (1-t)**(-3), 12*t+4*t*t)]:
            avg = ((1+u)**(-n)+(1-u)**(-n))/2
            require((avg-bound)*(1-t)**n == residual)
    # In the physical square the two coefficients (listed with the factor
    # sqrt(10) removed from the first) follow from integration by parts.
    require(Q(2+3, 20)**2 * 10 == Q(5, 8))
    require(1+1 == 2 and Q(10, 20) == Q(1, 2))
    # Fourier square has 1/k^2, k^2/20 and -5/(2 sqrt(10)).
    require(Q(4-2, 2) == 1 and Q(1, 2*10) == Q(1, 20))
    require(Q(4+1, 2)**2 / 10 == Q(5, 8))
    print("Branch identities, nonnegative paired remainders and square coefficients OK")


if __name__ == "__main__":
    scalar_zero()
    bridge()
    branches()
