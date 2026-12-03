# SPDX-License-Identifier: Apache-2.0
"""Independent disk-overlap quadrature for the two-window test in PC-674."""
from fractions import Fraction
from math import asin, cos, hypot, pi, sin

import numpy as np


def disk_average(radius, separation, nodes, weights):
    # The difference of two uniform disk centers has radial density from the
    # area of their intersection. Set |Y-X| = 2 a sin(u) to smooth the edge.
    total = normalization = second_moment = 0.0
    angles = pi * (1 + nodes)
    for node, weight in zip(nodes, weights):
        u = (pi / 4) * (1 + node)
        t = sin(u)
        radial_weight = 4 * weight * t * cos(u) * (pi / 2 - u - t * cos(u))
        r = 2 * radius * t
        kernel = sum(w * asin(1 / hypot(separation + r * cos(angle), r * sin(angle)))
                     for angle, w in zip(angles, weights)) / 2
        total += radial_weight * kernel
        normalization += radial_weight
        second_moment += radial_weight * r * r
    assert abs(normalization - 1) < 2e-14
    assert abs(second_moment - radius * radius) < 2e-14
    return total


def audit():
    nodes, weights = np.polynomial.legendre.leggauss(40)
    for a in (0.1, 0.25, 0.49):
        def coefficient(R):
            return R**3 * (disk_average(a, R, nodes, weights) - 1 / R)
        coarse, fine = coefficient(24), coefficient(48)
        extrapolated = (4 * fine - coarse) / 3
        predicted = 1 / 6 + a * a / 4
        assert abs(extrapolated - predicted) < 2e-7
        print(f"a={a:.2f}: disk-overlap R^-3 coefficient {extrapolated:.9f}, formula {predicted:.9f}")
    # Exact relaxed maximum over the cross-bin speed rectangle and the disk
    # of position offsets. The offset can align with the normal to v-w.
    for a, R, m, M in ((0.10, 3.0, 0.6, 1.0), (0.25, 10.0, 1.0, 2.0),
                        (0.48, 231.31, 0.5, 3.0)):
        fa, fR, fm, fM = map(lambda value: Fraction(str(value)), (a, R, m, M))
        ratio = 2 * fM * fR / (fm * (1 - 2 * fa))
        count = 1 + ratio.numerator // ratio.denominator
        h = 2 * M / count
        dx, dy = m, h
        vx_norm = hypot(dx, dy)
        nx, ny = dy / vx_norm, -dx / vx_norm
        z = R + 2 * a * nx, 2 * a * ny
        relaxed_max = 2 * a + R * h / hypot(m, h)
        assert abs(z[0] * nx + z[1] * ny - relaxed_max) < 1e-12
        assert relaxed_max < 1
        print(f"R={R:g}, a={a:.2f}, bins={count}: sharp relaxed normal separation {relaxed_max:.12f} < 1")


if __name__ == "__main__":
    audit()
