"""Reproduce the finite-energy thermal replacer versus identity examples.

Run with Python 3, NumPy and SciPy. The second optimization uses full numerical
simplex constraints instead of the cutoff or its stationarity equations.
"""

import numpy as np
from scipy.optimize import brentq, minimize


def cutoff_values(cutoff, ratio):
    numbers = np.arange(np.ceil(cutoff), dtype=float)
    noise = (1 - ratio) * ratio**numbers
    slopes = 1 - numbers / cutoff

    def root_terms(scale):
        square_roots = np.sqrt(1 - scale * slopes)
        deficits = scale * slopes / (1 + square_roots)
        return deficits / noise, square_roots

    scale = brentq(lambda z: root_terms(z)[0].sum() - 1, 0, 1, xtol=2e-15)
    terms, roots = root_terms(scale)
    weights = terms / roots
    distance = 1 / weights.sum()
    probabilities = distance * weights
    return np.dot(numbers, probabilities), distance, probabilities


def optimal_state(ratio, energy):
    upper = 2.0
    while cutoff_values(upper, ratio)[0] < energy:
        upper *= 2
    cutoff = brentq(
        lambda c: cutoff_values(c, ratio)[0] - energy, 1, upper, xtol=2e-14
    )
    mean, distance, probabilities = cutoff_values(cutoff, ratio)
    assert abs(mean - energy) < 2e-11
    return distance, probabilities


def phase_test(ratio, energy):
    q0 = 1 - ratio
    q1 = q0 * ratio
    a, b = q0 * (1 - energy), q1 * energy
    linear = 1 - a - b
    root = (linear + np.sqrt(linear**2 + 4 * energy * (1 - energy)
                             * (q0 + q1 - q0*q1))) / 2

    def deficit(x):
        return x * (2 + x) / (1 + x)**2

    return root, deficit(a / root) - 2 * deficit(b / root)


def check_full_simplex(ratio, energy, distance, probabilities):
    numbers = np.arange(len(probabilities) + 7)
    noise = (1 - ratio) * ratio**numbers
    initial = np.zeros(len(numbers))
    initial[0] = 1.0
    result = minimize(
        lambda p: -np.sum(p / (distance + noise*p)), initial,
        method="SLSQP", jac=lambda p: -distance / (distance + noise*p)**2,
        bounds=[(0, 1)] * len(numbers),
        constraints=[
            {"type": "eq", "fun": lambda p: p.sum() - 1,
             "jac": lambda p: np.ones_like(p)},
            {"type": "ineq", "fun": lambda p: energy - numbers @ p,
             "jac": lambda p: -numbers},
        ],
        options={"ftol": 2e-13, "maxiter": 1500},
    )
    assert result.success, result.message
    assert abs(result.fun + 1) < 5e-8


def check_schmidt_reduction():
    rng = np.random.default_rng(384)
    for _ in range(48):
        ratio = rng.uniform(0.08, 0.95)
        size = 5
        noise = (1 - ratio) * ratio**np.arange(size)
        schmidt = rng.dirichlet(np.ones(size))
        basis, _ = np.linalg.qr(rng.normal(size=(size, size))
                                + 1j*rng.normal(size=(size, size)))
        weights = abs(basis)**2
        amplitudes = (basis * np.sqrt(schmidt)).T.flatten()
        difference = (np.outer(amplitudes, amplitudes.conj())
                      - np.diag(np.kron(schmidt, noise)))
        distance = np.linalg.eigvalsh(difference)[-1]
        # Omitted output photon numbers above size-1 contribute only a
        # negative block and do not change this positive eigenvalue.
        secular = np.sum(weights * schmidt[None, :] /
                         (distance + noise[:, None] * schmidt[None, :]))
        assert abs(secular - 1) < 2e-12
        diagonal = weights @ schmidt
        assert np.sum(diagonal / (distance + noise * diagonal)) > 1 + 1e-6


if __name__ == "__main__":
    for ratio in (0.1, 0.5, 0.85, 0.99):
        threshold = brentq(lambda e: phase_test(ratio, e)[1], 0, 1)
        assert threshold > 1/3
        print(f"r={ratio:.2f} two-number threshold E_c={threshold:.9f}")

    for ratio, energy in [(0.1, 0.2), (0.5, 1/3), (0.5, 0.8), (0.5, 2),
                          (0.85, 0.6), (0.85, 1.5), (0.85, 4.5)]:
        distance, p = optimal_state(ratio, energy)
        noise = (1 - ratio) * ratio**np.arange(len(p))
        direct = np.linalg.eigvalsh(np.outer(np.sqrt(p), np.sqrt(p))
                                   - np.diag(noise * p))[-1]
        assert abs(direct - distance) < 2e-11
        if len(p) == 2:
            assert abs(phase_test(ratio, energy)[0] - distance) < 2e-11
        check_full_simplex(ratio, energy, distance, p)
        print(f"r={ratio:.2f} E={energy:.6f} M={len(p)-1} "
              f"P_err={(1-distance)/2:.10f}")
    check_schmidt_reduction()
    print("All seven cutoff/Helstrom/simplex examples and 48 raw-probe checks passed.")
