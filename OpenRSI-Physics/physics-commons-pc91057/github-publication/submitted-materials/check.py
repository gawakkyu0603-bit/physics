"""Exact finite consistency checks for PC-91057. Run with python check.py."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Run without -O so the exact checks execute.")

gamma = Q(5, 3)
lam = Q(13, 7)  # arbitrary test value, not an eigenvalue
b, w = Q(2, 5), Q(3, 7)
# Test f=1+r^2. Each tuple lists coefficients of powers 0, 2, 4.
ff = (1, 2, 1)
FF = (1, 2, 1+4*gamma/7)


def moment(poly, n, l, r):
    return sum(c * (r**j-l**j) / j for i, c in enumerate(poly)
               for j in [2*i+n+1])


# On each open interval m = a + z*r^3, rho = z.
regions = [(Q(0), b, 0, 1-w+w/b**3), (b, Q(1), w, 1-w)]


def integral(t):
    # H = low/t^3 + high, with low, high polynomials on either side of b.
    low = high = Q(0)
    for l, r, a, z in regions:
        if t > l:
            u = min(t, r)
            low += a * moment(FF, 1, l, u) + 2*z*moment(FF, 4, l, u)
            low -= lam*moment(ff, 4, l, u)
        if t < r:
            high += z*moment(FF, 1, max(l, t), r)
    return low, high


def check(t, a, z):
    m = a + z*t**3
    f = 1+t**2
    X = 2*t**2
    F = f**2 + gamma*4*t**4/7
    F1 = 4*t+4*(1+4*gamma/7)*t**3
    low, high = integral(t)
    low1 = (a*t+2*z*t**4)*F-lam*t**4*f**2
    low2 = (a+8*z*t**3)*F+(a*t+2*z*t**4)*F1
    low2 -= lam*t**3*(4*f**2+2*f*X)
    high1 = -z*t*F
    high2 = -z*(F+t*F1)
    H = low/t**3+high
    H1 = low1/t**3-3*low/t**4+high1
    H2 = low2/t**3-6*low1/t**4+12*low/t**5+high2
    assert 3*H+t*H1 == 3*high + m*F/t - lam*t**2*f**2
    assert 4*H1+t*H2 == (m/t**2*(gamma*X**2+2*f*X-f**2-4*(F-f**2))
                          - 2*lam*t*(f**2+f*X))
    assert F-f**2 <= gamma*X*f
    return H, H1


for k in range(1, 101):
    t = Q(k, 100)
    derivatives = [check(t, a, z) for l, r, a, z in regions if l <= t <= r]
    assert len(set(derivatives)) == 1
print("PASS 100 rational radii, including the jump and surface, (5) and (12)")

for k in range(1, 301):
    y = Q(k, 100)
    h = y**2-Q(5, 3)+Q(2, 3)/y**3
    assert 3*y**3*h == (y-1)**2*(3*y**3+6*y**2+4*y+2)
    assert (h == 0) if y == 1 else (h > 0)
print("PASS 300 tangent-gap values, including the only zero")

# Near the core for sufficiently large cap, 2*lambda*t^3/m <= 1.
# After dropping +2fX, negative costs in (12) are bounded by
# 2 f^2 + (4 gamma + 1) fX inside the bracket.
delta = Q(1, 100)
j = 2*delta/(1-delta)*((1+delta)/(1-delta))**4
cost = 2*j**2+(4*gamma+1)*j
assert cost < gamma/2
print("PASS delta=1/100 leaves at least Gamma/2 for mixed terms")
