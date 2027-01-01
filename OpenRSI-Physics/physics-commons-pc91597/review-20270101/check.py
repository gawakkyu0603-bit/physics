"""PC-91597 phase constants, rigorous fixed-point intervals.
Python 3.9+ standard library. No floating-point input or assertion guard.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt

S = 10**58


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def ceil(a, b):
    return -((-a) // b)


class Ball:
    """Integer endpoints in units of 1/S."""
    def __init__(self, a, b=None):
        if b is None:
            p = F(a)
            self.l = p.numerator*S // p.denominator
            self.h = ceil(p.numerator*S, p.denominator)
        else:
            self.l, self.h = a, b
        require(self.l <= self.h, "interval")

    def __add__(self, y):
        y = ball(y)
        return Ball(self.l+y.l, self.h+y.h)

    __radd__ = __add__

    def __neg__(self):
        return Ball(-self.h, -self.l)

    def __sub__(self, y):
        return self+(-ball(y))

    def __rsub__(self, y):
        return ball(y)-self

    def __mul__(self, y):
        y = ball(y)
        p = [a*b for a in (self.l, self.h) for b in (y.l, y.h)]
        return Ball(min(p)//S, ceil(max(p), S))

    __rmul__ = __mul__

    def inverse(self):
        require(self.l > 0, "positive divisor")
        return Ball(S*S//self.h, ceil(S*S, self.l))

    def __truediv__(self, y):
        return self*ball(y).inverse()

    def __rtruediv__(self, y):
        return ball(y)*self.inverse()

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "nonnegative power")
        if n == 0:
            return Ball(1)
        z = self**(n//2)
        u = z*z
        return u*self if n%2 else u

    def sqrt(self):
        require(self.l >= 0, "square root")
        return Ball(isqrt(S*self.l), isqrt(S*self.h)+1)

    def widen(self, err):
        b = ball(err).h
        return Ball(self.l-b, self.h+b)

    def bounded(self, x):
        return max(abs(self.l), abs(self.h)) <= ball(x).l

    def display(self, name, digits=12):
        d = 10**digits
        def dec(k):
            return str(k//d)+"."+str(k%d).zfill(digits)
        a, b = (d*self.l)//S, ceil(d*self.h, S)
        require(a > 0 and b-a <= 4, name)
        print(name, "["+dec(a)+", "+dec(b)+"]")


def ball(x):
    return x if isinstance(x, Ball) else Ball(x)


def atan_inv(n):
    # Alternating series at 1/n.
    v = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(50))
    return Ball(v).widen(F(1, 101*n**101))


pi = 16*atan_inv(5)-4*atan_inv(239)


def log(x):
    u = ball(x)
    for _ in range(4):
        u = u.sqrt()
    y = (u-1)/(u+1)
    require(y.bounded(F(1,4)), "log series")
    z = sum(y**(2*j+1)/(2*j+1) for j in range(44))
    return (32*z).widen(F(32*16, 15*89*4**89))


def exp(x):
    require(x.bounded(4), "exp series")
    y = Ball(1)
    for j in range(100,0,-1):
        y = 1+x*y/j
    return y.widen(F(2*4**101, factorial(101)))


def sincos(x):
    require(x.bounded(4), "trigonometric series")
    z = -(x*x)
    a = sum(z**j/factorial(2*j+1) for j in range(48))*x
    b = sum(z**j/factorial(2*j) for j in range(48))
    err = F(4**96, factorial(96))
    return a.widen(err), b.widen(err)


def powers(x, n):
    u, v = sincos(pi*x)
    a, b = Ball(0), Ball(1)
    for j in range(n):
        a, b = a*v+b*u, b*v-a*u
        yield a, b


def moment(j):
    return F(comb(2*j,j),4**j)


def geometry():
    a = (2-Ball(3).sqrt())/(2+Ball(3).sqrt())
    b = (Ball(5).sqrt()-2)/(2+Ball(5).sqrt())
    ratio = a/(a+b)
    require(a.bounded(F(8,100)) and b.bounded(F(6,100)), "slit")
    require(ratio.bounded(F(3,5)), "log ratio")
    Z, ln, xn = Ball(0), Ball(0), Ball(0)
    A = log(4/a)
    B = -log(a+b)
    require(A.bounded(5) and (-log(b)).bounded(5), "geometry tails")
    c1 = [ratio**k/k for k in range(1,109)]
    c2 = [(-a*b)**k/k for k in range(1,109)]
    for j in range(12):
        t = a**(2*j)*moment(j)
        Z += t*moment(j)
        ln += t*moment(j)*(A-sum(F(2,i) for i in range(j+1,2*j+1)))
        col = B*moment(j)
        for k in range(1,109):
            col += (c1[k-1]*(moment(k)*moment(j)/comb(k+j,k))
                    -c2[k-1]*moment(j+k))
        xn += t*col
    tail = F(8,100)**24/(1-F(8,100)**2)
    log_tail = 4*F(3,5)**109/(109*(1-F(3,5)))
    Z = Z.widen(tail)
    return ln.widen(5*tail)/Z, xn.widen(5*tail+log_tail)/Z


def green(L, omega, y):
    # Value at depth L*y and derivative in y divided by pi.
    q = exp(-pi*pi/L)
    require(q.bounded(F(1,10)), "strip series")
    val, der = Ball(0), Ball(0)
    for n, ((a,_),(b,c)) in enumerate(zip(powers(omega,30),powers(y,30)),1):
        weight = 4*a*q**n/(1-q**(2*n))
        val += weight*b/n
        der += weight*c
    err = F(6,10**31)
    return val.widen(err), der.widen(err)


L, x0 = geometry()
w = x0/L
L.display("L")
x0.display("minus log rho")
w.display("omega")
y0 = Ball(F(517490987525223,10**15))
y1 = Ball(F(517490987525225,10**15))
require(green(L,w,y0)[1].l > 0, "left derivative")
require(green(L,w,y1)[1].h < 0, "right derivative")
y = Ball(y0.l, y1.h)
g = green(L,w,y)[0]
ratio = exp(-g/(1+w))
down = y+g/(L+x0)  # -x_c/Lambda for the representative -Lambda < x_c < 0
mod_one = 1-down
y.display("critical depth / L")
g.display("Green value")
ratio.display("liminf / limsup")
mod_one.display("minimum phase (x_c / Lambda) mod 1, delta = d_0 exp(x) e_N")
down.display("downward distance from d_0 in periods (-x_c / Lambda)")
exp(-(L+x0)*down).display("d_min / d_0 (downward representative)")
require(down.l > S//2 and down.h < S, "downward distance")
require(mod_one.l > 0 and mod_one.h < S//2, "minimum phase mod 1")
print("Certified enclosures passed.")

