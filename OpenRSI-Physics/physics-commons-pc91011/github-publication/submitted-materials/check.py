"""Exact algebra checks for the graphical-flow argument of PC-91011.

No discretization of the flow. Assertions in this file exercise auxiliary
identities only. The proof of the global theorem is in solution.md.
"""
from fractions import Fraction as F
from itertools import product


def angle_test():
    # Signed singular slopes include the weak area-decrease boundary.
    slopes = [F(0), F(1), F(-1), F(2), F(-3), F(1, 2), F(-1, 3)]
    directions = [(r, s) for r, s in product(slopes, repeat=2) if abs(r*s) <= 1]
    # The unit basis and its pair sums determine quadratic forms by polarization.
    unit = [tuple(int(i == j) for j in range(6)) for i in range(6)]
    hs = unit + [tuple(x+y for x, y in zip(unit[i], unit[j]))
                 for i in range(6) for j in range(i)]
    seen = 0
    for r, s in directions:
        jac = r*s
        volume_squared = (1+r*r)*(1+s*s)
        assert volume_squared == 1+r*r+s*s+jac*jac
        assert volume_squared >= (1-jac)**2
        for a, b, c, d, e, f in hs:
            H2 = a*a+2*b*b+c*c+d*d+2*e*e+f*f  # |A|^2
            cross = a*e-b*d+b*f-c*e
            plus, minus = H2-2*cross, H2+2*cross
            assert 0 <= plus <= 2*H2 and 0 <= minus <= 2*H2
            assert ((1+jac)*plus+(1-jac)*minus)/2 == H2-2*jac*cross
            grad = (r*a+s*e)**2+(r*b+s*f)**2
            Q = H2-2*jac*cross+grad
            assert Q == H2+r*r*(a*a+b*b)+s*s*(e*e+f*f)+2*jac*(b*d+c*e)
            # Rational lower check. The full inequality uses the two 2x2 blocks.
            assert Q >= F(29, 100)*H2
            seen += 1
    # With the claimed sharp mixed-term estimate the shifted block
    # diagonal entries are 2/sqrt(2), 1/sqrt(2); their product is one.
    for r, s in directions:
        assert 1-(r*s)**2 >= 0
    print("Signed slope pairs", len(directions))
    print("Polarization samples", seen)


def barrier_test():
    beta = F(1, 8)
    assert beta-4*beta**2 == F(1, 16)
    for g in (F(0), F(1, 2), F(1)):
        for c in (1, 5, 36, 100):
            L2 = 16*c
            assert (beta-4*g*beta**2)*L2+2*g*beta >= c
    print("Gaussian barrier coefficient", beta-4*beta**2)


def restoration_test():
    # The Jacobian matrix of the vertical coordinate change is [[1,0],[p,J]].
    # Multiply by its inverse on the right before taking the final determinant.
    seen = 0
    for a, b, c, d in product(range(-2, 3), repeat=4):
        j = a*d-b*c
        if j <= 0:
            continue
        for p in (F(0), F(1, 3), F(-4, 7)):
            A, B, C, D = a-b*p/j, F(b,j), c-d*p/j, F(d,j)
            assert A*D-B*C == 1
            seen += 1
    print("Vertical restoration cases", seen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    angle_test()
    barrier_test()
    restoration_test()
    print("PASS auxiliary identities")
