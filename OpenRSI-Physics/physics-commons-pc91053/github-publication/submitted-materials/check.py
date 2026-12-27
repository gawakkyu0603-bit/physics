"""Exact coefficient identities and numerical diagnostics for PC-91053.
Python 3 standard library. The diagnostics use rounded contacts and are not enclosures.
"""
from fractions import Fraction as F
from math import exp, log, fsum


def transport():
    # Compare coefficients from the unsimplified linearized split of w'
    # with the integrated formulas. Here u is independent with u'=3u/2.
    for i in range(1, 200):
        v = F(i, 200)
        q, u = 1-v, 1+v
        d, B = v/u, 1+v
        dw = -1+B/(d*u)+v*v/(d*u*q)
        de = -u/2+v*v/(d*d*u)
        dj = -(2*d+q/u)+(B+q)/u+v*v/(u*q)
        dx = q/(d*u)
        k = v*v/(d*q)
        kp = u*((1+v/2)/q**2+3*v/(2*q))
        assert dw == 1/v+v/q and de == u/2 and k == v*u/q
        assert dj == (v*v+q*q)/(q*u) and dx == q/v
        assert de+kp-dw*k == u*(F(1, 2)+2*v*q)/q**2
        assert (1/v-F(7, 3)/(2+v)+F(2, 3)/q)*(1+v/2) == dw
    print("PASS 199 exact rational transport tests")


def contacts():
    # Rounded central values of the contact box, ZC section 6, proposal #9305.
    s, depth, l, m, b = -.377354640293, .539187146379, -1.502829432863, -.250500563852, 1.028807263486
    t = s-1-depth
    a = t-depth
    theta = (b-m)/(b-l)
    rho = (b-m)/(-(a+t)/4-m)
    L = b-m+rho*(m-a)
    def base(x):
        return b+x/2
    def left_a(x):
        return -theta*(l+x/2)
    def left_b(x):
        return b-m+rho*(m+x/2)
    def area(f, p, q):
        return (q-p)*f((p+q)/2)
    assert abs(area(left_b, a, t)) < 1e-13
    A1 = area(left_a, s, m)-area(left_a, l, s)+(1-theta)*area(base, m, b)
    B1 = area(left_b, s, m)-area(left_b, t, s)+area(base, m, b)
    R = (-A1)/(B1-A1)*L*abs(a)**(-2/3)
    def profile(x):
        return sum(j*(max(x-z, 0)**3*2/3+.75*z*max(x-z, 0)**2)
                   for z, j in [(a, -1), (t, 2), (s, -2)])
    T = profile(b)
    assert max(abs(profile(m)), abs(profile(l)-T)) < 2e-10
    C = (6.75/T)**(1/3)
    print(f"Diagnostics A1={A1:.9f} B1={B1:.9f} R={R:.9f} C={C:.9f}")
    return R, C


def incoming(n):
    # q=q0*z^3 cancels the endpoint singularity in (2).
    y0 = log(1.5)
    v0 = 2*(exp(y0/2)-1)
    q0 = 1-v0
    g = (q0/1.5)**(2/3)*((2+v0)/3)**(7/3)/v0
    def antiderivative(y):
        return exp(y/2)-1.2*exp(-2.5*y)+exp(-2*y)
    def integrand(z):
        q = q0*z**3
        v = 1-q
        y = 2*log(1+v/2)
        u = (1+v/2)**3
        X0 = exp(y)*(antiderivative(y)-antiderivative(y0))
        G = v0/v*((2+v)/(2+v0))**(7/3)*z**2
        factor = 6*q0*z**2/(2+v)
        return G*(-u/2-(q*q+v*v)/(q*u)+q/v*X0)*factor
    return g*(v0*exp(1.5*y0)/q0+fsum(integrand((i+.5)/n) for i in range(n))/n)


if __name__ == "__main__":
    transport()
    R, C = contacts()
    for n in (1024, 4096, 16384, 65536):
        M = incoming(n)
        coeff = -C**(4/3)*R*M/(6*3.375)
        print(f"Midpoint n={n:5d} M0={M:.10f} correction={coeff:.10f}")
