"""Checks of three scalar estimates in the 3D cutoff propagation proof."""

from fractions import Fraction
from math import pi, sqrt

from scipy.integrate import quad


def weight(time):
    return (1+time)**-1.5


for height, speed in [(0.25, 0.001), (1.0, 0.04), (16.0, 0.5), (1.0, 7.0)]:
    split = height/speed
    near = quad(lambda u: speed*u*weight(u), 0, split, epsabs=2e-12)[0]
    far = quad(lambda u: height*weight(u), split, float("inf"), epsabs=2e-12)[0]
    exact = 4*height/(sqrt(1+height/speed)+1)
    assert abs(near+far-exact) < 5e-10
    assert exact <= 4*sqrt(height*speed)
    print(f"M={height:g} nu={speed:g} weighted increment={exact:.9f}")

c = 1/(6*sqrt(pi))
transition = c**(2/3)
constant = (1+transition)**1.5
assert constant < 2
for u in [1e-6, 0.01, transition, 0.3, 2, 31, 1e4]:
    assert min(1, c*u**-1.5) <= (constant+1e-14)*weight(u)
print(f"Unit-ball free cutoff constant bound={constant:.9f}")

# ||w||_1=2; sum_{j>=0} w(j)<=1+int w=3; free cutoff constant<2.
pulse_bound = Fraction(2**2*2*3*1000**2, 10**8)
assert pulse_bound == Fraction(6,25) < 1
print(f"Squared Schur bound for the large pulse example <= {pulse_bound}")

pointwise_bound = 2**1.5*2*(2*3*1000/10**8)
assert pointwise_bound < 0.00034
print(f"Two-sided pointwise contraction bound <= {pointwise_bound:.9f}")

conv_constant = 2**2.5*2
for t in [0.05, 0.3, 1, 5, 40, 400]:
    value = 2*quad(lambda s: weight(s)*weight(t-s), 0, t/2, epsabs=2e-12)[0]
    assert value <= conv_constant*weight(t)
print("Six convolution values satisfy the analytic uniform majorant.")
