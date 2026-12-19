# SPDX-License-Identifier: Apache-2.0
"""Exact scalar checks for the PC-273 conditional upper bound."""
from fractions import Fraction as F
from pathlib import Path
from sites import SITES

if not __debug__:
    raise RuntimeError('Run with Python assertions enabled.')


def phase(sign, m, n):
    return sign*F(m*m-n*n, m*m+n*n), sign*F(2*m*n, m*m+n*n)


def mul(z, w):
    x, y = z
    u, v = w
    return x*u-y*v, y*u+x*v


def norm2(z):
    return z[0]**2 + z[1]**2


def residual2(j, target, component, pivot):
    if j == 6:
        assert pivot == target
        return F(0)
    if j == 7:
        assert target[0]*component[0] + target[1]*component[1] >= 0
        return norm2(target) + norm2(component)
    return norm2((target[0]-component[0], target[1]-component[1]))


params = (
    (1, 2, -1), (1, 9512, 7143), (1, 9, 8), (-1, 3, 2), (-1, 1, 0),
    (1, 1, 0), (1, 3, 1), (-1, 2, -1), (1, 1, 0), (-1, 16353, 5462),
    (-1, 10421, 2777),
)
table = SITES
assert len(table) == len(params) == 11
a = F("1.64486292"), F(0)
b = F("1.85355709"), F("-.53876768")
alpha, beta = table[5][:2], table[5][2:]
assert mul(a, beta) != mul(b, alpha)
bound = F("2.606611987")
worst = F(0)
for j, ((x, y, u, v), item) in enumerate(zip(table, params), 1):
    z = phase(*item)
    assert norm2(z) == 1
    hi = max(residual2(j, (x, y), mul(a, z), alpha),
             residual2(j, (u, v), mul(b, z), beta))
    print(f"site {j:2d}  squared residual <= {hi}  slack {float(bound**2-hi):.10g}")
    worst = max(worst, hi)
print(f"smallest squared slack: {bound**2-worst}")
assert bound**2 > worst
print("All scalar inequalities verified.")
