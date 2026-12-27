"""PC-91080 supplementary checks. Run python -B check.py with NumPy and SciPy.

Rational checks of the margins and finite moment correction are followed by
floating-point diagnostics for the curvature operator. The proof is analytic.
"""
from fractions import Fraction as Q
from itertools import product
from math import pi, sqrt, cos

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def margins():
    r = Q(3, 5)
    if (7*r**3/32)**2 >= (1-r)**3/25:
        raise AssertionError("operator margin")
    m = Q(1, 2)
    lo = Q(7, 10)
    A = Q(598, 1000)
    B = Q(367, 1000)
    if not (m/(1-m)/(4*lo) < A*A and
            (Q(13, 10)*m)**2/(9*(1-m)*lo) < B*B and
            A+B < Q(97, 100)):
        raise AssertionError("value margin")
    print("PASS rational margins (3) < 1/5 and (12) < 97/100")


def gram_correction():
    # Solve exactly for a mixed-power trial, t(1-t)/N²+t^(3/2)(1-t)/N.
    # The example tests cancellation, not the decay proved for gap profiles.
    checks = 0
    for n in [2, 3, 4, 8, 12, 16]:
        def moment(i):
            return Q(1, n*n*(i+2)*(i+3))+Q(4, n*(2*i+5)*(2*i+7))

        def wmoment(i):
            return Q(2, (i+3)*(i+4)*(i+5))

        mat = [[wmoment(i+j) for j in range(n)] + [moment(i)]
               for i in range(n)]
        for j in range(n):
            v = mat[j][j]
            if v <= 0:
                raise AssertionError(("nonpositive pivot", n, j))
            mat[j] = [x/v for x in mat[j]]
            for i in range(n):
                if i != j:
                    mat[i] = [x-mat[i][j]*y for x, y in zip(mat[i], mat[j])]
        coeffs = [row[-1] for row in mat]
        for i in range(n):
            # Independently integrate w expanded as t²-2t³+t⁴.
            value = sum(c*(Q(1, i+j+3)-Q(2, i+j+4)+Q(1, i+j+5))
                        for j, c in enumerate(coeffs))
            if value != moment(i):
                raise AssertionError(("incorrect cancellation", n, i))
            checks += 1
    print(f"PASS {checks} exact moment cancellations by weighted correction")


def operator_checks():
    # In (2), switch the order in the second term using u=z*v.
    # Differentiating (1-u)^(3/2)*G_u(rho)/sqrt(u) in u gives
    # -(1-rho)*sqrt(u(1-u))*G'_u(rho)/u². Consequently (2) equals
    # rho³/pi times the average integral with density z*sqrt(z(1-z))*G_z.
    # Compare monomial moments with this equivalent single integral.
    errors = []
    for m, a, j in product((.25, 1/3, .5), (.7, .75, .8), (0, 1, 2, 5)):
        rho = m/(m+a*(1-m))

        def integrand(z, form):
            G = 1/(sqrt(1-rho)*(1-rho*z))
            Gp = G*(.5/(1-rho)+z/(1-rho*z))
            factor = G-(1-rho)*Gp/(2+j) if form == 0 else z*G
            return sqrt(z*(1-z))*(rho*z)**j*factor

        values = [rho**3/pi*quad(integrand, 0, 1, args=(k,),
                               epsabs=1e-13, epsrel=1e-13)[0] for k in (0, 1)]
        errors.append(abs(values[0]-values[1]))
    if max(errors) > 1e-12:
        raise AssertionError("operator moment mismatch")
    print(f"PASS {len(errors)} numerical comparisons of (2), max error {max(errors):.3g}")


angles, weights = np.polynomial.legendre.leggauss(64)
angles = pi*(angles+1)/4
weights = pi*weights/4


def nonlinear(m, a, t, eps, omega):
    """Return N_0''/c from the moving-root integral, before freezing coefficients.

    Use q(s)=a*s+(1-a)*s²+eps*(t/omega)²*(1-cos(omega*s/t)).
    The frequency and dyadic t give q(1)=1. Curvature is 2(1-a)+eps*cos.
    Put s=t*y, U=H(t*y)/t and R=S(t)/t.
    """
    kap = m/(1-m)

    def U(y):
        V = a*y+(1-a)*t*y*y+eps*t*2*(np.sin(omega*y/2)/omega)**2
        return (1-t*y)*V/(1-t*V)

    R = brentq(lambda y: y+U(y)/kap-1, 0, .8, xtol=1e-15)
    y = R*np.sin(angles)**2
    dy = R*np.sin(2*angles)
    Z = R-y+(U(R)-U(y))/kap
    J = a+2*(1-a)*t*y+eps*t*np.sin(omega*y)/omega
    terms = J*np.sqrt(kap/U(y))*dy*(.5/((1-y)*np.sqrt(Z))-np.sqrt(Z)/(1-y)**2)
    return np.dot(terms, weights)/(pi*t)


def limiting(m, a, omega):
    rho = m/(m+a*(1-m))

    def integrand(z):
        return z*sqrt(z*(1-z))*cos(omega*z*rho)/((1-z*rho)*sqrt(1-rho))

    return rho**3/pi*quad(integrand, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]


def moving_root_checks():
    previous = 1
    for n in (8, 32, 128, 512, 2048, 8192):
        errors = []
        for m, a, w in product((.25, 1/3, .5), (.72, .75, .78), (2*pi, 6*pi)):
            plus = nonlinear(m, a, 1/n, .02, w)
            minus = nonlinear(m, a, 1/n, -.02, w)
            errors.append(abs((plus-minus)/.04-limiting(m, a, w)))
        err = max(errors)
        print(f"t=1/{n}, {len(errors)} oscillating pairs, max difference {err:.3g}")
        if err >= previous:
            raise AssertionError(("convergence diagnostic", n, err))
        previous = err
    if previous >= 3e-6:
        raise AssertionError("final diagnostic error")
    print("PASS moving-root numerical diagnostics")


if __name__ == "__main__":
    margins()
    gram_correction()
    operator_checks()
    moving_root_checks()
    print("No discretization or numerical value of K is needed by the proof.")
