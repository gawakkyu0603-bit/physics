"""PC-90999. Exact checks of the trial and constants. No large LP is run."""
from fractions import Fraction as F
from math import comb, factorial, isqrt, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def atan_inv(x):
    s = sum(F((-1)**i, (2*i+1)*x**(2*i+1)) for i in range(20))
    return s, s + F(1, 41*x**41)


def root(x):
    q = 10**24
    k = isqrt((x.numerator*q*q)//x.denominator)
    return F(k, q), F(k+1, q)


def display(label, lo, hi):
    q = 10**10
    left = (lo*q).__floor__()
    right = (hi*q).__ceil__()
    assert 0 < left < right
    print(f"{label}: [{left//q}.{left%q:010d}, {right//q}.{right%q:010d}]")


a, b = atan_inv(5)
c, d = atan_inv(239)
pl, ph = 16*a-4*d, 16*b-4*c
assert 3 < pl < ph < F(22, 7)
alpha, w, h, amp = F(7, 2), 10, F(1, 7), F(13, 2)
u = 1-h*h


def cos_moment(k):
    return F(0) if k % 2 else F(comb(k, k//2), 2**k)


def middle(radial):
    # Strip off pi times the common phase 2**(-iw).
    scale = h*h/16 if radial else u/32

    def moment(k):
        return cos_moment(k) - (cos_moment(k+2) if radial else 0)

    const = scale*(moment(0)+h*h*moment(2))
    x, y = F(1), F(0)
    real = imag = F(0)
    for k in range(32):
        real += x*moment(k)
        imag += y*moment(k)
        x, y = (x*(2-k)-w*y)*h/(k+1), (y*(2-k)+w*x)*h/(k+1)
    # For k >= 32 the successive absolute ratio is at most 1/7.
    assert 6*32 > 103
    tail = (abs(x)+abs(y))*F(7, 6)
    lo, hi = root(real*real+imag*imag)
    return const*pl, const*ph, scale*pl*(lo-tail), scale*ph*(hi+tail)


p, P, r, R = middle(True)
t, T, v, V = middle(False)
# |Beta(7/2+iw,3/2)|^2 = pi * tanh(pi*w) * ratio
ratio = F(1, 4*w)*prod(w*w+F(2*j+1, 2)**2 for j in range(3))
ratio /= prod(w*w+j*j for j in range(1, 5))
lo = root(pl*(1-F(2, 2**60))*ratio)[0]
hi = root(ph*ratio)[1]
radlo = (5*pl/128)*r/hi
radhi = (5*ph/128)*R/lo
attenlo, attenhi = root(alpha**2/(alpha**2+w*w))
assert amp*(P+radhi) < F(62, 1000)
assert amp*(T+V) < F(994, 1000)
triallo = 1+amp*(radlo*attenlo-P)
trialhi = 1+amp*(radhi*attenhi-p)
assert F(10030185542, 10**10) < triallo < trialhi < F(10030185543, 10**10)
assert triallo/(1+F(512,10**10)) > F(10030185,10**7)
display("Radial positivity load", amp*(p+radlo), amp*(P+radhi))
display("Circular positivity load", amp*(t+v), amp*(T+V))
display("Peak of limiting trial", triallo, trialhi)


def half_gamma(k):
    # Gamma(k+1/2) / sqrt(pi)
    return F(factorial(2*k), 4**k*factorial(k))


# Apply the inverse then the forward pressure map to powers x^a.
for i in [0, 1]:
    m = i+3
    beta_i = F(factorial(i))*half_gamma(1)/half_gamma(i+2)
    for a in range(6+2*i, 6+2*i+33):
        inv = 2*factorial(a)*half_gamma(0)/half_gamma(a-m+1)
        forward = beta_i*half_gamma(a-m+1)*half_gamma(i+2)/factorial(a)
        assert inv*forward == 1
assert F(2, 3)*half_gamma(4)*half_gamma(2)/factorial(6) == F(7, 1536)
assert alpha*F(5, 128)*F(256, 35) == 1
assert prod(range(5, 8)) == 210 and prod(range(6, 10)) == 3024
assert 4*(210*15+3024*10//4) < 512*32*pl
print("Abel inverse and forward map: 66 exact power tests passed")

assert F(12012*factorial(6)**2, factorial(13)) == 1
assert 12012*2**6*12**5 < 10**12
assert 24*(1+F(1, 1-F(1, 4))**2) < 100
assert 1+F(10, 100)+F(1, 4) < 2
assert 2+F(1, 4)+F(4, 100) < 4
assert F(16*(512+7)+2, 1-F(7, 16))+512 < 20000
print("Smoothing, commutator, rounding and stopping constants passed")
print("Checks are local. The convergence proof is analytic.")
