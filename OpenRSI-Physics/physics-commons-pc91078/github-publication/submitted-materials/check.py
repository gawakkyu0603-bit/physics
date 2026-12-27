"""Reproducible floating-point checks for PC-91078. Run python -B check.py.

Requires NumPy and SciPy. The checks probe formulas and sample strings.
They neither optimize over designs nor prove convergence to a unique tangent.
"""
from math import sqrt
import platform

import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh, solve_banded
from scipy.special import hyp2f1


def profile():
    # Independent implementations of Zhang and Cui's IVP and hypergeometric formula.
    def rhs(t, y):
        a, da = y
        return da, sqrt(t) * (0.25 * a - t * da) / (1 + t**2.5)

    ivp = solve_ivp(rhs, [0, 1], [0, 1], method="DOP853", rtol=1e-12, atol=1e-14,
                    dense_output=True)
    assert ivp.success
    b, db = ivp.y[:, -1]
    scale = 1 / (2 * db - b / 2)

    def raw_hyp(t):
        z = -(t**2.5)
        u = hyp2f1(1/5, 3/5, 7/5, z)
        du = (3/35) * hyp2f1(6/5, 8/5, 12/5, z)
        return t * u, u + 2.5 * z * du

    b1, db1 = raw_hyp(1)
    hyp_scale = 1 / (2 * db1 - b1 / 2)

    def eval_hyp(t):
        a, da = raw_hyp(t)
        return hyp_scale * a, hyp_scale * da

    ts = np.linspace(0, 1, 251)
    maxerr = np.max(np.abs(scale * ivp.sol(ts) - np.array([eval_hyp(t) for t in ts]).T))
    assert maxerr < 1e-10
    a, da = eval_hyp(1)
    assert abs(2 * da - a/2 - 1) < 1e-10

    def tail(t):
        a, da = eval_hyp(t)
        return (a/2 - t*da)**2 / t if t else 0.0

    energy = quad(lambda t: eval_hyp(t)[1]**2 + tail(t), 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
    assert 0.71540 < energy < 0.71541
    print(f"IVP versus hypergeometric maximum error {maxerr:.3g}, E {energy:.12f}")
    print("Homogeneous row tail, normalizing density constant c=1")
    for r in [2, 4, 16, 64, 256]:
        res = r**2 * quad(tail, 0, 1/r, epsabs=1e-15, epsrel=1e-13)[0]
        print(f"R/y {r:3d}, (R/y)^2 tail {res:.10f}")
    print(f"Small-t predicted limiting coefficient {scale**2/8:.10f}")
    assert abs(res - scale**2/8) < 1e-6


def string():
    # Positive discrete masses approximate a singular component on a
    # positive continuous background. This tests the separated-variable
    # estimates without declaring discrete strings to satisfy (7).
    n = 319
    length = 1.0
    h = length / (n + 1)
    x = np.arange(1, n + 1) * h
    mass = np.sqrt(x)*h
    mass[[35, 130, 240]] += [0.1, 0.5, 0.3]
    L = (np.diag(np.full(n, 2.0)) - np.eye(n, k=1) - np.eye(n, k=-1))/h
    lam, e = eigh(L, np.diag(mass))
    point_trace = np.sum(x*(1-x)*mass)
    assert abs(sum(1/lam) - point_trace) < 1e-9
    slopes = np.diff(np.pad(e, ((1, 1), (0, 0))), axis=0) / h
    derivative_ratio = np.max(np.max(abs(slopes), axis=0)/(lam*sqrt(sum(mass))))
    assert derivative_ratio <= 1 + 1e-10
    print(f"String trace error {abs(sum(1/lam)-point_trace):.3g}, "
          f"maximum derivative ratio {derivative_ratio:.8f}")

    def B(z):
        # B'' = z m B, values 0,1 at the ends
        banded = np.vstack((-np.ones(n), 2 + z*h*mass, -np.ones(n)))
        rhs = np.zeros(n)
        rhs[-1] = 1
        return np.r_[0, solve_banded((1, 1), banded, rhs), 1]

    vals = []
    for z in [1, 10, 100, 1000, 10000]:
        b = B(z)
        deriv = np.diff(b)/h
        assert min(deriv) >= -1e-12
        residual = np.max(abs(np.diff(deriv) - z*mass*b[1:-1]))
        assert residual < 1e-10
        vals.append(b[(n+1)//2])
        print(f"lambda {z:5d}, B(1/2) {vals[-1]:.6g}, slope-jump error {residual:.3g}")
    assert all(u > v for u, v in zip(vals, vals[1:]))


if __name__ == "__main__":
    print("Python", platform.python_version(), "NumPy", np.__version__, "SciPy", scipy.__version__)
    profile()
    string()
    print("Checks passed.")
