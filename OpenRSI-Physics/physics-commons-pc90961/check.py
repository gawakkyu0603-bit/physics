"""Exact finite regression checks for the manuscript. Python >= 3.10, SymPy 1.13.1 for the appendix checks."""
from fractions import Fraction as F
from itertools import product


def det(a, b, c):
    return dot(a, cross(b, c))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def v(t):
    return (1, 8+t, 28+(7+t)*(8+t))


def coefficients():
    for t in range(-24, -1):
        a = 2*t-2
        w = (1, 8+2*t+a, 28+(7+2*t)*(8+2*t+a)+(8+t)*a)
        assert w == tuple(b+F(a, t)*(b-c) for b, c in zip(v(2*t), v(t)))
        assert det(v(-1), v(t), w) != 0
        for j in range(2*t, t):
            assert det(v(-1), v(t), v(j)) == (t+1)*(j+1)*(j-t)
    print("simple pole: parity-step multiplier and intervening determinants OK")
    cases = 0
    for m in range(-12, 13):
        if abs(m) <= 1:
            continue
        a = F(-m*(m-1), 4)
        c = 2*a*(2*a-m)
        lam = m*(4*m-6)+4*a
        assert m*(2*m-2)*c*(lam-m*(3*m-4)) == -m*m*(2*m-2)*c != 0
        for k, ell in product(range(-15, 16), range(1, 14)):
            d = 4*a*ell+2*m*(k-ell-m+1)
            left = (m*(k-m-ell+2)+2*a*ell-4*a)*d+2*c*ell
            q = k+1-F((m+1)*ell, 2)
            assert left == 2*m*m*(q*(q-m)+F((m*m-1)*ell, 4))
            assert (left == 0) == (ell == 1 and k in (m, m-1))
            cases += 1
    print("signed-degree variation:", cases, "triples OK")


# Cartesian jets in three displacements, truncated at total order four.
zero = (0, 0, 0)
order = 4


class Jet:
    def __init__(self, data):
        if isinstance(data, dict):
            self.c = {k: v for k, v in data.items() if v}
        else:
            self.c = {zero: F(data)} if data else {}

    def __add__(self, other):
        other = jet(other)
        c = self.c.copy()
        for k, w in other.c.items():
            c[k] = c.get(k, 0)+w
        return Jet(c)

    __radd__ = __add__

    def __neg__(self):
        return Jet({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = jet(other)
        c = {}
        for (x, y, z), a in self.c.items():
            for (i, j, k), b in other.c.items():
                p = (x+i, y+j, z+k)
                if sum(p) <= order:
                    c[p] = c.get(p, 0)+a*b
        return Jet(c)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0 and isinstance(n, int)
        result = Jet(1)
        for _ in range(n):
            result = result*self
        return result

    def value(self):
        return self.c.get(zero, 0)


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def grad(a):
    out = []
    for i in range(3):
        c = {}
        for key, value in a.c.items():
            if key[i]:
                idx = list(key)
                idx[i] -= 1
                c[tuple(idx)] = value*key[i]
        out.append(Jet(c))
    return tuple(out)


def inverse_radius(q, radius):
    assert q.value() == radius**2
    term = Jet(F(1, radius))
    result = term
    for j in range(1, order+1):
        term = term*(q-radius**2)*F(1-2*j, 2*j*radius**2)
        result += term
    return result


def tests(phi):
    b = grad(phi)
    assert sum(grad(b[i])[i].value() for i in range(3)) == 0
    h = dot(b, b)
    j = dot(b, grad(h))
    l = dot(b, grad(j))
    X = cross(grad(h), grad(j))
    D = dot(b, X)
    return (dot(X, grad(l)).value(), D.value(), dot(X, grad(D)).value())


def coefficient(xs, k):
    # Lagrange interpolation on 0,1,... up to degree len(xs)-1.
    result = F(0)
    for i, value in enumerate(xs):
        c = [F(1)] + [F(0)]*k
        for j in range(len(xs)):
            if j != i:
                c = [(c[h-1]*(h > 0)-j*c[h])/(i-j) for h in range(k+1)]
        result += value*c[k]
    return result


def cartesian():
    point = (1, 2, 2)
    x, y, z = tuple(Jet({zero: F(point[i]), tuple(int(j == i) for j in range(3)): F(1)})
                    for i in range(3))
    u = inverse_radius(x*x+y*y+z*z, 3)
    for phi in (z+u, u+z*z-(x*x+y*y)*F(1, 2), z*u**3+u+z, z*z-y*y+3*x):
        assert tests(phi)[::2] == (0, 0)
    print("Cartesian axial and translational controls OK at", point)
    for name, phi in (("uniform plus transverse dipole", z+x*u**3),
                      ("simple pole plus quadrupole", u+x*x-y*y),
                      ("higher pole", (x*x-y*y)*u**5)):
        vals = tests(phi)
        assert vals[0] and vals[2]
        print(name, "nonzero Y and XD:", *vals[::2])
    # Y has degree 2+3+4=9 in the potential. Check two leading cubic
    # coefficients by Cartesian jets against the manuscript reductions.
    vals = [tests(z+t*x*u**3)[0] for t in range(10)]
    g = grad(x*u**3)[2]
    g_z = grad(g)[2]
    W = det(grad(g), grad(g_z), grad(grad(g_z)[2])).value()
    assert coefficient(vals, 3) == 8*W != 0
    print("uniform limit: cubic coefficient of Y =", 8*W)
    vals = [tests(u+t*(x*x-y*y))[0] for t in range(10)]
    # t_index = -3, a = -8, f = omega_x^2 - omega_y^2.
    # d f ^ d A on the unit sphere = 32 omega_x omega_y omega_z d area.
    sphere = F(32*1*2*2, 3**3)
    radial = F(-1, 3**(24-9))
    predicted = radial*4*(-8)*F(11, 3)*det(v(-1), v(-3), v(-6))*sphere
    assert coefficient(vals, 3) == predicted != 0
    print("simple pole: cubic coefficient of Y =", predicted)
    # XD has degree 5+6=11 in phi. Compute its leading perturbation.
    base = z*z-y*y
    vals = [tests(base+t*u)[2] for t in range(12)]
    assert vals[0] == 0 and coefficient(vals, 1) != 0
    print("planar plus monopole: linear coefficient of XD =", coefficient(vals, 1))


if __name__ == "__main__":
    coefficients()
    cartesian()
    print("Main-text checks passed.")


def flux_checks():
    """Exact regression checks for the exterior nonzero-flux supplement.

    Run with Python 3 and SymPy 1.13.1. Keep assertions enabled.
    """
    from sympy import (Matrix, Poly, Rational as R, diff, expand, factor,
                       sqrt, symbols)
    a,b,c,x,y,t,r=symbols('a b c x y t r')
    M2=(2*t*(t-1)*r*(r-1)*(r-2)*(r-3)/((2*t-1)*(2*t-3))
        -4*(t-1)*r*r*(r-1)*(r-2)/(2*t-1)+6*(t-1)**2*r**2*(r-1)**2/(2*t-1)**2)
    assert factor(M2-6*r*(r-1)*(2*t-r)*(2*t-r-1)*(t-1)/((2*t-3)*(2*t-1)**2))==0
    print('leading M2',factor(M2))
    vars=(a,b,c)
    Q=a*a+b*b+c*c
    def lap(f):
        return expand(sum(diff(f,i,2) for i in vars))
    def pair(f,g):
        return expand(sum(diff(f,i)*diff(g,i) for i in vars))
    alpha=(3+sqrt(5))/2
    def model(t):
        if t==3:
            return a*b*c,4+0*x,4*x,4*y+12*x*x
        if t==4:
            return (5*(a**4+b**4+c**4)-3*Q**2)/4,72+72*x,8-2*y+72*x+48*x*x,72*y+192*x+24*x*y+576*x*x
        raw=(b*b-alpha*c*c)*(c*c-alpha*a*a)*(a*a-alpha*b*b)
        return (21*(sqrt(5)-2)*raw/4-Q**3/4,960+960*x,
                192-12*y+960*x+660*x*x,960*y+11520*x+240*x*y+23040*x*x+5040*x**3)

    def check(t):
        q=2*t-2
        # Identity checks on concrete homogeneous polynomials in a,b,c.
        X,A,B,C=model(t)
        X=expand(X)
        Y=pair(X,X)
        assert lap(X)==0
        assert expand(Matrix([[diff(p,v) for v in vars] for p in (Q,X,Y)]).det())!=0
        for Z,d,f in [(lap(Y),q-2,A),(pair(X,Y),t+q-2,B),(pair(Y,Y),2*q-2,C)]:
            s=0
            for (i,j),coef in Poly(f,x,y).terms():
                h=d-i*t-j*q
                assert h>=0 and h%2==0
                s+=coef*X**i*Y**j*Q**(h//2)
            assert expand(Z-s)==0
        print(t,'model OK')
        return recurrence(t,A,B,C,y,1)

    def recurrence(t,A,B,C,Y,weight):
        q=2*t-2
        def gamma(f,g):
            return expand((Y-t*t*x*x)*diff(f,x)*diff(g,x)
                          +(B-t*q*x*y)*(diff(f,x)*diff(g,y)+diff(f,y)*diff(g,x))
                          +(C-q*q*y*y)*diff(f,y)*diff(g,y))
        def L(f,n):
            return expand(gamma(x,diff(f,x))+gamma(y,diff(f,y))-t*(t+1)*x*diff(f,x)
                          +(A-q*(q+1)*y)*diff(f,y)+n*t*(n*t+1)*f)
        G=[1+0*x,x]
        for n in range(2,5):
            H=[]; P=[]; V=[]
            for k in range(n+1):
                f=lambda i:G[i] if i<n else 0*x
                H.append(expand(sum((1+t*i)*(1+t*(k-i))*f(i)*f(k-i)+gamma(f(i),f(k-i))
                                    for i in range(k+1))))
                P.append(expand(sum((1+t*i)*(4+t*(k-i))*f(i)*H[k-i]+gamma(f(i),H[k-i])
                                    for i in range(k+1))))
                V.append(Matrix([f(k),H[k],P[k]]))
            D=0
            for i in range(n):
                for j in range(1,n+1-i):
                    k=n+1-i-j
                    col=Matrix([(h+t*i)*u for h,u in zip((1,4,7),V[i])])
                    D+=Matrix.hstack(col,V[j].diff(x),V[k].diff(y)).det()
            D=expand(D)
            R0=(-D/(4*(t-1)*(n*t-1)*(n*t-t))).integrate(y)
            M=L(R0,n)
            assert M.coeff(y,2)==0
            R1=R0-M.coeff(y).integrate(x).integrate(x)/weight
            M=L(R1,n)
            G.append(expand(R1-M.coeff(x,0)/(n*t*(n*t+1))
                            -x*M.coeff(x,1)/(n*t*(n*t+1)-t*(t+1))))
            M=L(G[-1],n)
            print('n',n,'D',D,'G',G[-1],'L',M)
            if M!=0:
                assert n=={2:4,3:4,4:3,6:3}[t]
                assert M=={2:-R(104,7)*T,3:-R(64288,1287),4:R(150255,572),6:R(1409100,323)}[t]*x*x
                return
        assert False
    if __name__ == "__main__":
        T,U=symbols('T U')
        print('t=2, symbolic T and U')
        recurrence(2,2*T,2*T*x+4*U,2*T*y+4*U*x,4*y,4)
        for j in (3,4,6):
            check(j)
        print('All flux checks passed.')


if __name__ == "__main__":
    flux_checks()
