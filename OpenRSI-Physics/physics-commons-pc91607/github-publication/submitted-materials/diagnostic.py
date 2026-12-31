"""Diagnostics for the degree and order recurrences. Python 3 standard library."""
from cmath import exp
from fractions import Fraction
from math import comb, cos, factorial, pi, sin, sqrt


def harmonic(l, m, t, p):
    if m < 0:
        return (-1)**(-m)*harmonic(l, -m, t, p).conjugate()
    # Associated Legendre polynomials, including the Condon-Shortley sign.
    a, b = 0, 1
    for j in range(1, m+1):
        b *= -(2*j-1)*sin(t)
    for j in range(m+1, l+1):
        a, b = b, ((2*j-1)*cos(t)*b-(j+m-1)*a)/(j-m)
    return sqrt((2*l+1)*factorial(l-m)/(4*pi*factorial(l+m)))*b*exp(1j*m*p)


def xstep(l, m):
    for e in (1, -1):
        u = l+e*m
        yield l+1, m+e, -e/2*sqrt((u+1)*(u+2)/((2*l+1)*(2*l+3)))
        if abs(m-e) < l:
            yield l-1, m-e, -e/2*sqrt((u-1)*u/((2*l-1)*(2*l+1)))


def mx(l, m):
    for e in (1, -1):
        if abs(m+e) <= l:
            yield m+e, sqrt((l-e*m)*(l+e*m+1))/2


def phase(l):
    return exp(0.137j*l*l+0.137j*l/7)


def ratio(l):
    return phase(l+1)*phase(l).conjugate()


def trial(l, m):
    errors = []
    for t,p in ((0.31,0.58),(1.08,-0.78),(2.01,1.13),(2.9,2.41)):
        predicted = sum(a*harmonic(j,n,t,p) for j,n,a in xstep(l,m))
        errors.append(abs(predicted - sin(t)*cos(p)*harmonic(l,m,t,p)))
    # Compare the coefficient blocks with -i [S^*XS, X] at unit scale,
    # and [A^*, A] with the angular momentum ladder formula.
    J,C = {},{}
    for j,n,a in xstep(l,m):
        for k,u,b in xstep(j,n):
            direct = -1j*(phase(j)/phase(k) - phase(l)/phase(j))
            if k == l:
                block = (2*ratio(l).imag if j>l else -2*ratio(l-1).imag)
                C[u] = C.get(u,0)+(j-l)*a*b
            elif k > l:
                block = -1j*(ratio(l+1)-ratio(l)).conjugate()
            else:
                block = 1j*(ratio(k+1)-ratio(k))
            J[k,u] = J.get((k,u),0)+(direct-block)*a*b
    d = (2*l-1)*(2*l+1)*(2*l+3)
    C[m] = C.get(m,0)+1/d
    for n,a in mx(l,m):
        for u,b in mx(l,n):
            C[u] = C.get(u,0)-4*a*b/d
    return max(errors), max(map(abs,J.values())), max(map(abs,C.values()))


def main():
    tests = [trial(l,m) for l in range(21) for m in range(-l,l+1)]
    if max(max(t) for t in tests) >= 1e-11:
        raise ArithmeticError("basis diagnostic")
    print(len(tests), "basis vectors, four angles, derivative and ladder tests passed")
    for n in range(61):
        average = Fraction(2*comb(2*n+2,n+1),(2*n+1)*4**(n+1))
        if average != Fraction(comb(2*n,n),(n+1)*4**n):
            raise ArithmeticError("azimuthal moment")
    print("61 even moments agree exactly with the semicircle law")


if __name__ == "__main__":
    main()
