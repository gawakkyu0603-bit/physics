"""Run with python -B check.py. All arithmetic is exact. No third party packages."""
import json
import platform
from fractions import Fraction as Q
from itertools import product


def tents():
    # A translated interval, with ell arbitrary here.
    ell = Q(7, 13)
    points = [ell * (1 + Q(i, 4)) for i in range(5)]
    vals = [0, -1, 0, 1, 0]
    area = size = moment = slope = Q(0)
    for a, b, f, g in zip(points, points[1:], vals, vals[1:]):
        area += (b - a) * (f + g) / 2
        size += (b - a) * (abs(f) + abs(g)) / 2
        moment += (b - a) * ((2 * a + b) * f + (a + 2 * b) * g) / 6
        slope = max(slope, abs((g - f) / (b - a)))
    assert (area, size, moment, slope) == (0, ell / 2, ell**2 / 8, 4 / ell)
    assert 2 * moment - 2 * (ell / 32) * size > ell**2 / 8
    assert ell / 128 + ell / 64 < ell / 32
    # Check that the sign of the physical slope equals sigma at both sides.
    for sigma, eps in product([-1, 1], repeat=2):
        ap = -sigma * eps
        assert ap * (-2 * eps) / 2 == sigma
    d = 16 * ell
    assert d / 32 < 2 * ell < 4 * ell < d / 3
    return dict(area=str(area), abs_integral_over_ell=str(size / ell),
                moment_over_ell_squared=str(moment / ell**2),
                max_slope_times_ell=str(slope * ell), slope_sign_cases=4)


def cantor(depth):
    # Piecewise-linear approximations on triadic cells. Each listed step
    # carries 1/2**depth variation, on a cell of width 1/3**depth.
    steps = [1]
    for _ in range(depth):
        steps = steps + [0] * len(steps) + steps
    steps += [-a for a in reversed(steps)]
    height = [-(2**depth)]
    for a in steps:
        height.append(height[-1] + 2 * a)
    assert height == height[::-1] and height[0] == height[-1]
    assert sum(height[:-1]) == 0
    assert sum(steps[:3**depth]) == 2**depth == -sum(steps[3**depth:])
    assert steps[3**depth-1:3**depth+1] == [1, -1]
    return dict(depth=depth, mean=0, positive_mass=1, negative_mass=1,
                max_abs_slope=str(Q(3, 2)**depth))


def transfers(n):
    # Every reference path q has increments +/-1. Labels pass through
    # every bond, whether or not the list itself changes.
    count = 0
    for dirs in product([-1, 1], repeat=n-1):
        q = [0]
        for d in dirs:
            q.append(q[-1] + d)
        for bits in product([-1, 1], repeat=n):
            x = [2 * a + i % 2 for i, a in enumerate(bits)]
            labels = list(range(n))
            r = [(a - b) // 2 for a, b in zip(x, q)]
            degrees = [[0] * n for _ in range(n)]
            for t in range(2 * n):
                for i in range(t % 2, n-1, 2):
                    a, b = labels[i:i+2]
                    donor, recipient = (a, b) if q[i] < q[i+1] else (b, a)
                    degrees[donor][recipient] += 1
                    if r[donor] > r[recipient]:
                        r[donor] -= 1
                        r[recipient] += 1
                    labels[i:i+2] = b, a
                    h, k = x[i:i+2]
                    sign = 1 if h > k else -1
                    x[i:i+2] = k + sign, h - sign
                assert x == [q[i] + 2 * r[label] for i, label in enumerate(labels)]
            assert labels == list(range(n))
            for i in range(n):
                assert sum(degrees[i]) == n - 1
                for j in range(i):
                    assert degrees[i][j] + degrees[j][i] == 2
            count += 1
    return dict(n=n, cases=count)


if __name__ == "__main__":
    print(json.dumps(dict(python=platform.python_version(), tents=tents(),
                          approximations=[cantor(n) for n in (1, 3, 6, 9)],
                          transfers=[transfers(n) for n in (2, 4, 6)]), indent=2))
