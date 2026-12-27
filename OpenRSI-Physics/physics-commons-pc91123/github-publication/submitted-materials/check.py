"""Exact unit-strength cross-check for the connection formula in proof.md.

Only Python 3.10+ standard-library functions are used. This verifies a value
of the formula, independently of the real-time integration in the proposal.
The theorem for all positive strengths is analytic.
"""

from fractions import Fraction as F


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def connection(left, N=276):
    """Enclose value and positive-coordinate derivative at coordinate 1/2.

    For a=1 put phi=sqrt(1-u)*Q in (8). The equation in x=u (left)
    or x=1-u (right) is A phi'' + B phi' + C phi=0 with
    A=8x-4x^2-8x^3+4x^4 and B,C listed below in ascending order.
    Compute l=3*sqrt(2)*phi_L on the left and r=phi_R on the right.
    """
    require(N >= 32, "minimum truncation")
    if left:
        B = (-16, 2, 6)
        C = (-8, -1, 5)
        c = [F(0), F(0), F(0), F(1)]
    else:
        B = (8, 14, -6)
        C = (-4, -9, 5)
        c = [F(1)]
    while len(c) <= N:
        j = len(c)
        rhs = F(0)
        for k, a in enumerate((-4, -8, 4), 1):
            i = j-k
            if i >= 0:
                b = B[k] if k < 3 else 0
                rhs += (a*i*(i-1)+b*i+C[k-1])*c[i]
        c.append(-rhs/(j*(8*(j-1)+B[0])))

    # For j >= 32 the three lag multipliers in the numerator are bounded
    # by (5,9,5)*j^2 in absolute value. The denominator is >= 7*j^2.
    # Hence, for rho=7/4, |c_j| <= M*rho^(j-N) beyond N by induction.
    rho = F(7, 4)
    require(5/rho+9/rho**2+5/rho**3 < 7, "coefficient majorant")
    M = max(abs(c[N-i])*rho**i for i in range(3))
    q = rho/2
    tail = M/2**N*q/(1-q)
    dtail = 2*tail*(N+1/(1-q))
    value = sum(v/2**j for j, v in enumerate(c))
    deriv = sum(2*j*v/2**j for j, v in enumerate(c))
    require(value > tail and deriv > dtail, "positive midpoint values")
    return value-tail, value+tail, deriv-dtail, deriv+dtail


def atan(x, m=24):
    require(0 < x < 1 and m % 2 == 0, "atan parameter")
    low = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(m))
    return low, low + x**(2*m+1)/(2*m+1)


def sinh(x, m=28):
    low, term = F(0), x
    for j in range(m):
        low += term
        term *= x*x/((2*j+2)*(2*j+3))
    ratio = x*x/((2*m+2)*(2*m+3))
    require(x > 0 and ratio < 1, "sinh tail")
    return low, low+term/(1-ratio)


def main():
    l, L, dl, dL = connection(True)
    r, R, dr, dR = connection(False)
    # At u=1/2 the Wronskian gives c_*=(l'*r+l*r')/sqrt(2).
    # Thus |r(a=1)|=pi*(l'*r+l*r')/(4*sinh(pi)).
    a, A = atan(F(1, 5))
    b, B = atan(F(1, 239))
    pi, PI = 16*a-4*B, 16*A-4*b
    m = pi*(dl*r+l*dr)/(4*sinh(PI)[1])
    M = PI*(dL*R+L*dR)/(4*sinh(pi)[0])
    require(0 < m < M < 1, "amplitude")
    # Round outward before evaluating the last arctangents.
    S = 10**22
    lo, hi = F((S*m)//1, S), F(1+(S*M)//1, S)
    p, P = 2*atan(lo)[0]/PI, 2*atan(hi)[1]/pi
    require(F("0.15824817") < lo < hi < F("0.15824818"), "amplitude benchmark")
    require(F("0.09991537") < p < P < F("0.09991538"), "density benchmark")
    for name, low, high in [("|r(1)|", lo, hi), ("P(1)", p, P)]:
        x, y = (10**18*low)//1, 1+(10**18*high)//1
        require(0 < x < y < 10**18, "format")
        print(f"0.{x:018d} < {name} < 0.{y:018d}")


if __name__ == "__main__":
    main()
