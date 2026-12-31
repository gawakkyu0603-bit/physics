"""Independent rational enclosure of the run frequency slope. Python 3.9+."""
from math import isqrt

S = 10**32
N = 140


class I:
    """Both endpoints are integer multiples of 1/S."""
    def __init__(self, a, b=None):
        if b is None:
            self.lo = self.hi = a*S
        else:
            if a > b:
                raise ArithmeticError("empty interval")
            self.lo, self.hi = a, b

    def __add__(self, y):
        y = interval(y)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, y):
        y = interval(y)
        p = [x*z for x in (self.lo, self.hi) for z in (y.lo, y.hi)]
        return I(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = interval(y)
        if y.lo <= 0:
            raise ArithmeticError("denominator")
        return self*I(S*S//y.hi, -(-S*S//y.lo))

    def __rtruediv__(self, y):
        return interval(y)/self

    def sqrt(self):
        return I(isqrt(S*self.lo), isqrt(S*self.hi)+1)

    def display(self):
        return self.lo/S, self.hi/S


def interval(a):
    if isinstance(a, I):
        return a
    if type(a) is not int:
        raise TypeError
    return I(a)


def atan_inv(k):
    return sum(I((-1)**j)/((2*j+1)*k**(2*j+1)) for j in range(30)) + I(0, 1)


pi = 16*atan_inv(5)-4*atan_inv(239)


def complete(e):
    m = (1+e)/2
    # First N terms in sum c_j^2*m^j, c_j = binom(2j,j)/4^j.
    a, K, E = I(1), I(1), I(1)
    for j in range(1, N):
        a = a*m*(2*j-1)**2/(2*j)**2
        K = K+a
        E = E-a/(2*j-1)
    tail = I(0, (a*m/(1-m)).hi)
    K, E = pi*(K+tail)/2, pi*(E-tail)/2
    T = 2*K
    T1 = (E/(1-m)-K)/(2*m)
    T2 = (2*e*T1+T/4)/(1-e*e)
    return 4*E-T, -T/2-e*T1, -3*T1/2-e*T2


def half(e, r):
    # H integral with x = sqrt(2)*sin(theta/2).
    scale = 1/(1+e)
    a, b = [I(1)], [I(1)]
    for j in range(N):
        a.append(a[-1]*(2*j+1)/(4*j+4))
        b.append(b[-1]*(2*j+2*r+1)*scale/(2*j+2))
    if (scale*(2*N+2*r+1)/(2*N+2)).hi*4 >= 3*S:
        raise ArithmeticError("tail ratio")
    # Terms j>=N have sum <= 2*a_N and terms k>=N <= 4*b_N.
    tail = 2*a[N]*(sum(b[:N])+4*b[N])+4*b[N]*sum(a[:N])
    z = I(0, tail.hi)
    for j in range(N):
        for k in range(N):
            p = 2*(j+k)+1
            z = z+2*a[j]*b[k]/(p*(p+2))
    z = z*scale.sqrt()
    for j in range(r):
        z = -z*(2*j+1)*scale/2
    return z


def inside(value, lower, upper, den):
    if not lower*S < den*value.lo <= den*value.hi < upper*S:
        raise ArithmeticError(value.display())


if __name__ == "__main__":
    lo, hi = I(4623660514820)/10**13, I(4623660514822)/10**13
    for e, sign in ((lo,1),(hi,-1)):
        g = 2*(complete(e)[0]-half(e,0))
        print("g at bracket", g.display())
        if (sign*g).lo <= 0:
            raise ArithmeticError("root bracket")
    e = I(lo.lo,hi.hi)
    X, X1, X2 = complete(e)
    H1, H2 = half(e,1), half(e,2)
    C = 2*(H1-X1)
    O = -X
    O1 = X1-2*H1
    J = -O/2-e*O1
    k = C/J
    rho, w = e*k, (2*e).sqrt()
    mu = 1/(rho+2)
    s2 = 1-rho*rho/4
    g2, O2 = 2*(X2-H2), X2-2*H2
    Ge, We = -3*C/2+e*g2, 3*O1/2+e*O2
    Gff, Wff = e*Ge-3*e*C/2, e*We-3*J/2
    q0 = -(Ge-rho*We)/J + k*k*mu*(Gff+(2-2*rho)*Wff)/C
    qtilt = 8*k*k*mu*w*w*w*s2/C
    q = q0+qtilt
    omega = -q/(2*s2.sqrt())
    inside(q0,-148803,-148802,10**6)
    inside(qtilt,1305345,1305346,10**6)
    inside(q,1156543,1156544,10**6)
    inside(omega,-1140843,-1140842,10**6)
    for name in ("X","X1","X2","g2","O2","C","J","rho","q0","qtilt","q","omega"):
        print(name, globals()[name].display())
    print("PASS")
