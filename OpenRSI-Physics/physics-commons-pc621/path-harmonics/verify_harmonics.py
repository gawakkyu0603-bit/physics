"""Compare the harmonic overlap formula with direct cubature of an O(3) spin chain."""
import numpy as np
from numpy.polynomial.legendre import leggauss, legmul
from scipy.special import eval_legendre, ive


def sphere_rule(order):
    z, weights = leggauss(order)
    count = 2 * order
    phi = 2 * np.pi * np.arange(count) / count
    radius = np.sqrt(1 - z * z)[:, None]
    xyz = np.stack((radius * np.cos(phi), radius * np.sin(phi),
                    np.broadcast_to(z[:, None], (order, count))), axis=-1)
    return xyz.reshape(-1, 3), np.repeat(weights / (2 * count), count)


def direct(couplings, degrees, order):
    # The degree-i observable joins sites i and i+2. Integrate two adjacent
    # spins as the state; no harmonic transfer or Bessel identity is used.
    points, weights = sphere_rule(order)
    dot = np.clip(points @ points.T, -1, 1)
    state = weights[:, None] * weights[None, :] * np.exp(couplings[0] * dot)
    for strength, degree in zip(couplings[1:], degrees, strict=True):
        state = (state.T @ eval_legendre(degree, dot)) * np.exp(strength * dot) * weights
    return float(state.sum())


def ratio(degree, strength):
    if strength == 0:
        return float(degree == 0)
    return ive(degree + 0.5, strength) / ive(0.5, strength)


def formula(couplings, degrees):
    result = ratio(degrees[0], couplings[0]) * ratio(degrees[-1], couplings[-1])
    for i, (left, right) in enumerate(zip(degrees[:-1], degrees[1:]), 1):
        coeffs = legmul([0] * left + [1], [0] * right + [1])
        result *= sum(c * ratio(k, couplings[i]) for k, c in enumerate(coeffs))
    return float(result)


def run():
    for strengths, labels in [
        ([0.6, 1.7, 0.9], [2, 3]),
        ([1.1, 0.75, 2.1, 0.55], [2, 2, 2]),
        ([1.3, 0.95, 2.4, 1.8, 0.78], [2, 3, 1, 2]),
        ([1.3, 0.0, 2.4, 1.8, 0.78], [2, 2, 1, 2]),
    ]:
        red = [d if i % 2 == 0 else 0 for i, d in enumerate(labels)]
        blue = [d if i % 2 == 1 else 0 for i, d in enumerate(labels)]
        predicted = formula(strengths, labels)
        covariance = predicted - formula(strengths, red) * formula(strengths, blue)
        assert covariance >= -1e-15
        for order in (8, 12):
            norm = direct(strengths, [0] * len(labels), order)
            mixed, first, second = (direct(strengths, ds, order) / norm
                                    for ds in (labels, red, blue))
            error = max(abs(mixed - predicted), abs(mixed - first * second - covariance))
            assert error < (2e-8 if order == 8 else 5e-13), (order, error)
        print(f"degrees={labels} J={strengths} mixed={predicted:.12g} "
              f"covariance={covariance:.12g} max_error_order12={error:.2e}")


if __name__ == "__main__":
    run()
