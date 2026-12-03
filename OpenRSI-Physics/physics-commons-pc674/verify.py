"""Finite ingredients of the PC-674 necessary conditions, standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import asin, cos, floor, pi


def check_geometry():
    count = 0
    worst = Q(0)
    for a, m, M, R in product(
        [Q(1, 8), Q(1, 4), Q(3, 8)], [Q(1), Q(2)], [Q(2), Q(3)], [3, 7, 30]
    ):
        n = 1 + floor(2 * M * R / (m * (1 - 2 * a)))
        bin_width = 2 * M / n
        assert 2 * a + R * bin_width / m < 1
        for vx, vy in product([m, 2 * m, 2 * M], [-bin_width, Q(0), bin_width]):
            # Rational center-displacement perturbations on |e|=2a.
            for s in [Q(-3), Q(-1), Q(-1, 2), Q(0), Q(2, 3), Q(1), Q(2)]:
                ex = 2 * a * (1 - s * s) / (1 + s * s)
                ey = 4 * a * s / (1 + s * s)
                # Evaluate the distance by minimizing the quadratic in time.
                t = ((R + ex) * vx + ey * vy) / (vx * vx + vy * vy)
                closest_sq = (R + ex - t * vx) ** 2 + (ey - t * vy) ** 2
                assert closest_sq < 1
                worst = max(worst, closest_sq)
                count += 1
    print(f"Rational two-window minimizations: {count}; maximum squared distance {worst} < 1")


def check_signs():
    # Last category represents marks outside the selected sector or emptiness.
    weights = [[0, 2, 1, 2], [2, 0, 3, 1], [1, 3, 0, 2], [2, 1, 2, 4]]
    total = sum(map(sum, weights))
    prob = [[Q(value, total) for value in row] for row in weights]
    marginal = [sum(row) for row in prob]
    signed = []
    for signs in product([-1, 1], repeat=3):
        f = (*signs, 0)
        joint = sum(f[i] * f[j] * prob[i][j] for i, j in product(range(4), repeat=2))
        mean = sum(f[i] * marginal[i] for i in range(4))
        signed.append(joint - mean * mean)
    diagonal = sum(x * x for x in marginal[:3])
    assert sum(signed) / len(signed) == -diagonal
    assert diagonal >= sum(marginal[:3]) ** 2 / 3
    alpha = Q(0)
    for lhs, rhs in product(product([0, 1], repeat=4), repeat=2):
        cov = sum(lhs[i] * rhs[j] * (prob[i][j] - marginal[i] * marginal[j])
                  for i, j in product(range(4), repeat=2))
        alpha = max(alpha, abs(cov))
    assert diagonal <= max(map(abs, signed)) <= 4 * alpha
    print(f"Exact sign mean {-diagonal}; max absolute signed covariance {max(map(abs, signed))}; alpha {alpha}")


def check_velocity_line():
    count = 0
    for direction in [(3, 4), (4, -3), (0, 5)]:
        vx, vy = direction
        for x, y, n in product(range(-5, 6), range(-5, 6), [1, 2, 4]):
            t = -Q(x * vx + y * vy, n * (vx * vx + vy * vy))
            closest_sq = (x + n * vx * t) ** 2 + (y + n * vy * t) ** 2
            projection_sq = Q((vy * x - vx * y) ** 2, vx * vx + vy * vy)
            assert closest_sq == projection_sq
            count += 1
    print(f"Rational affine-line transverse projection identities: {count}")


def check_angle():
    n = 65536
    for R in (2, 4, 16, 64):
        # Unit separation direction rotated against a reference velocity.
        sampled = sum(abs(cos(2 * pi * (j + 0.5) / n)) < 1 / R for j in range(n)) / n
        formula = 2 / pi * asin(1 / R)
        assert abs(sampled - formula) <= 4 / n
        print(f"Independent velocity directions, R={R:2d}: formula={formula:.9f}, grid={sampled:.9f}")
    # Pushforward of a single circular spectral orbit, checked at interior thresholds.
    for cut in (-0.5, -0.25, 0.1, 0.6):
        sampled = sum(cos(2 * pi * (j + 0.5) / n) <= cut for j in range(n)) / n
        assert abs(sampled - (0.5 + asin(cut) / pi)) <= 2 / n
    print("Translated/rescaled arcsine projection reduces to four checked unit-orbit thresholds")


if __name__ == "__main__":
    check_geometry()
    check_signs()
    check_velocity_line()
    check_angle()
