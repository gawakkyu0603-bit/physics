"""Weighted, one-use checks, including zero positive eigenvalue on vacuum."""

import numpy as np
from scipy.optimize import minimize

from check_parallel import solve


def check_prior(prior, ratio, budget):
    error, p = solve(str(ratio), str(budget), 1, str(prior))
    gamma = prior-error
    noise = (1-ratio) * ratio**np.arange(len(p))
    probe = np.sqrt(p)
    eigenvalues = np.linalg.eigvalsh(prior*np.outer(probe, probe)
                                     - (1-prior)*np.diag(noise*p))
    assert abs(eigenvalues[-1]-gamma) < 1e-12
    assert gamma > 0 and np.all(p > 0) and len(p) >= 2
    numbers = np.arange(len(p)+6)
    noise = (1-ratio)*ratio**numbers
    initial = np.zeros(len(numbers))
    initial[0] = 1
    opt = minimize(
        lambda w: -prior*np.sum(w/(gamma + (1-prior)*noise*w)),
        initial, method="SLSQP",
        jac=lambda w: -prior*gamma/(gamma + (1-prior)*noise*w)**2,
        bounds=[(0, 1)]*len(numbers),
        constraints=[
            {"type": "eq", "fun": lambda w: w.sum()-1,
             "jac": lambda w: np.ones_like(w)},
            {"type": "ineq", "fun": lambda w: budget-numbers@w,
             "jac": lambda w: -numbers},
        ],
        options={"ftol": 3e-13, "maxiter": 2000},
    )
    assert opt.success, opt.message
    assert abs(opt.fun+1) < 2e-9
    vacuum_gain = max(0, prior-(1-prior)*(1-ratio))
    assert gamma > vacuum_gain
    print(f"prior_I={prior:.2f} r={ratio:.2f} E={budget:.2f} "
          f"M={len(p)-1} vacuum_positive_trace={vacuum_gain:.6f} "
          f"P_err={error:.10f}")


if __name__ == "__main__":
    for args in [(0.05, 0.5, 0.2), (0.2, 0.7, 1.0), (0.8, 0.5, 0.2),
                 (0.95, 0.45, 1.6)]:
        check_prior(*args)
    print("All four unequal-prior checks agree with direct diagonalization and simplex optimization.")
