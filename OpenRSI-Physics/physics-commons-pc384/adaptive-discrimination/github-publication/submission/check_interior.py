"""Rational interval certificate for the interior example. Standard library only."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __add__(self, other):
        other = bounds(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-bounds(other))

    def __rsub__(self, other):
        return bounds(other) + (-self)

    def __mul__(self, other):
        other = bounds(other)
        values = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = bounds(other)
        assert other.lo > 0 or other.hi < 0
        return self * Interval(1/other.hi, 1/other.lo)


def bounds(x):
    if isinstance(x, Interval):
        return x
    return Interval(F(x), F(x))


def sqrt_bounds(x):
    x = F(x)
    scale = 10**20
    floor = isqrt(x.numerator*scale**2 // x.denominator)
    lo, hi = F(floor, scale), F(floor + 1, scale)
    assert lo*lo <= x <= hi*hi
    return Interval(lo, hi)


def multiply(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def scaled(rows, divisor):
    return [[F(x, divisor) for x in row] for row in rows]


u = scaled([[36, 7, -5], [-10, 35, 13], [14, -11, 35]], 38)
inv = scaled([[36, -5, 7], [14, 35, -11], [-10, 13, 35]], 38)
root = (27 + sqrt_bounds(1033))/64
m = (root+F(1, 32))/(root+F(1, 8))
d0 = root/((root+F(1, 8))*(root+F(1, 8)))
d1 = root/((root+F(1, 32))*(root+F(1, 32)))


def response(eta):
    amp = sqrt_bounds(eta)
    gain = 2-eta
    transfer = [[1/gain, amp/(gain*gain)],
                [amp/(gain*gain), (eta + 2*(1-eta)**2)/gain**3]]
    first = [0, 1, 0]
    second = [0, 0, 1]
    metric = [2, 1, 1]
    w = [m, bounds(1), bounds(1)]
    t = [[transfer[first[i]][first[j]]*F(metric[j], 4) for j in range(3)]
         for i in range(3)]
    o = [[w[i]*w[j]*metric[j]*transfer[second[i]][second[j]]/(2*(1+m*m))
          for j in range(3)] for i in range(3)]
    z = multiply(multiply(u, t), inv)
    probability = sum(o[i][j]*z[j][i] for i in range(3) for j in range(3))
    energy = F(1, 4) + z[2][2]
    return probability, energy


low, high = F(1, 10_000), F(9999, 10_000)
f_low, e_low = response(low)
f_high, e_high = response(high)
adaptive = (1 - f_high + f_low)/2
parallel_bound = (1-root)/2 - F(3, 4)*(d1-d0)*sqrt_bounds(low/high)
assert F(365170, 10**7) < adaptive.lo <= adaptive.hi < F(365172, 10**7)
assert F(366695, 10**7) < parallel_bound.lo <= parallel_bound.hi < F(366697, 10**7)
assert e_low.hi < F(462625, 10**6) and e_high.hi < F(499997, 10**6)
assert parallel_bound.lo - adaptive.hi > F(15, 100_000)

# The simulated energy still lies inside the two-shell phase. Certified directly.
energy_in = F(1, 2) + F(3, 2)*sqrt_bounds(low/high)
alpha = F(1, 4)*(1-energy_in)
beta = F(1, 16)*energy_in
trace = 1-alpha-beta
discriminant = trace*trace + 4*energy_in*(1-energy_in)*F(19, 64)
disc_root = Interval(sqrt_bounds(discriminant.lo).lo, sqrt_bounds(discriminant.hi).hi)
new_root = (trace+disc_root)/2
def deficit(x):
    return 1-bounds(1)/((1+x)*(1+x))
cutoff_slack = deficit(alpha/new_root)-2*deficit(beta/new_root)
assert cutoff_slack.lo > F(86, 1000)
parallel_exact_simulator_bound = (1-new_root)/2
assert parallel_exact_simulator_bound.lo > F(367052, 10**7)
assert parallel_exact_simulator_bound.lo - adaptive.hi > F(18, 100_000)
print("Thermal occupancy 1; two uses; E=1/2; eta_low=1/10000, eta_high=9999/10000")
print("Rational interval estimates: adaptive error < 0.0365172; parallel error > 0.0367052")
print("Both energies are feasible: low < 0.462625; high < 0.499997")
print("Verified two-shell cutoff slack > 0.086; certified adaptive gap > 0.00018")
