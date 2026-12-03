# SPDX-License-Identifier: Apache-2.0
"""Check the finite-step joint-center bound, the sweep density and integer rounding."""
from itertools import permutations, product
import numpy as np


def spin_model(n, bonds):
    spins = np.array(list(product((-1, 1), repeat=n)))
    labels = np.arange(len(spins))
    log_weight = sum((j * spins[:, i] * spins[:, k] for i, k, j in bonds), np.zeros(len(spins)))
    pi = np.exp(log_weight)
    pi /= pi.sum()
    kernels = []
    for site in range(n):
        mate = labels ^ (1 << (n - site - 1))
        kernel = np.zeros((len(spins), len(spins)))
        kernel[labels, labels] = pi / (pi + pi[mate])
        kernel[labels, mate] = 1 - kernel[labels, labels]
        kernels.append(kernel)
    return spins, pi, kernels


def check_local_densities():
    error = 0.0
    checks = 0
    for couplings in [(0.34, 1.1), (-0.8, 0.0, 0.43)]:
        n = 1 + len(couplings)
        spins, pi, kernels = spin_model(n, [(0, i, j) for i, j in enumerate(couplings, 1)])
        theta = pi @ (kernels[0] @ spins[:, 0]) ** 2
        for order in permutations(range(n)):
            full_sweep = np.eye(len(pi))
            for site in order:
                full_sweep = full_sweep @ kernels[site]
                if site == 0:
                    bias = full_sweep @ spins[:, 0]
            i = np.argmax(bias)
            assert bias[i] > 0
            phi = ((full_sweep @ full_sweep)[i] / pi - 1) / bias[i]
            for t in (2, 3, 4, 6):
                target = pi * (1 + np.outer(bias * theta ** (t - 2), phi))
                actual = np.linalg.matrix_power(full_sweep, t)
                error = max(error, float(np.max(np.abs(target - actual))))
                checks += 1
    assert error < 2e-14
    print(f"{checks} sweep matrices across 30 local orders: maximum probability residual {error:.3g}")


def check_joint_centers():
    spins, pi, kernels = spin_model(6, [(0, 1, 0.31), (0, 2, 0.86), (3, 4, -0.51)])
    centers = (0, 3, 5)
    h = spins[:, centers]
    theta = np.array([pi @ (kernels[i] @ spins[:, i]) ** 2 for i in centers])
    kernel = sum(kernels) / 6
    mu = np.where((h == 1).all(axis=1), pi * 8, 0)
    for m in range(1, 24):
        mu = mu @ kernel
        bias = mu @ h
        cov = (h.T * mu) @ h - np.outer(bias, bias)
        assert np.max(np.triu(cov, 1)) <= 2e-14
        assert np.min(bias - theta ** (m / 6)) >= -2e-14
        delta = np.sum(np.abs(pi - mu)) / 2
        assert bias @ bias <= 4 * delta / (1 - delta) + 2e-14
    print("All 23 fixed-step laws satisfy the two-center covariance, bias and variation inequalities.")


def check_rounding():
    bounds = []
    for n in range(3, 11):
        t = 1
        while 2 * (n - 1) ** t > n**t:
            t += 1
        assert 8 * t >= 5 * n
        bounds.append(t)
    print("Exact one-spin integer lower bounds for n=3,...,10:", *bounds)
    for n in range(2, 201):
        for t in range(1, 4 * n):
            if (n == 2 and t == 1) or 8 * t >= 5 * n:
                assert n * (2 + (4 * t + n - 1) // n) <= 8 * t
    print("Rounding inequalities checked at integer budgets below 4n for n=2,...,200.")


if __name__ == "__main__":
    check_local_densities()
    check_joint_centers()
    check_rounding()
