"""PC-91023. Symbolic signs and finite diagnostics, not an asymptotic proof."""
import platform
import numpy as np
import scipy
from scipy.integrate import solve_ivp
import sympy as sy


def algebra():
    p, k, gamma, d = sy.symbols("p k gamma d")
    i = sy.I
    X = sy.Matrix([[0, 1], [1, 0]])
    Y = sy.Matrix([[0, -i], [i, 0]])
    D = sy.diag(1, -1)
    A = i*k*D - p*X
    C = (i*d*D + gamma*Y)/k
    Cs = (i*(sy.Rational(1, 2) - 2*p*gamma)*D - 2*p*d*Y)/k
    At = i*D/(2*k) - 2*gamma*X
    assert (At - Cs - C*A + A*C).applyfunc(sy.simplify) == sy.zeros(2)
    T = sy.Matrix(2, 2, sy.symbols("a:4"))
    assert (D*T + T*D)[1, 0] == 0
    u, v, m = sy.symbols("u v m")
    sh = sy.sinh
    green = sh(u)*sh(m-v) - sh(m)*sh(u-v) - sh(v)*sh(m-u)
    assert sy.expand(green.rewrite(sy.exp)) == 0
    print("symbolic compatibility, endpoint cancellation, Green identity OK")


def slope_rate(t, p):
    # Composite midpoint quadrature of (3), with cumulative left and right sums.
    n = len(p)
    u = 2*(np.cumsum(p)-p/2)/n
    m = 2*np.sum(p)/n
    left, right = np.sinh(u), np.sinh(m-u)
    return (right*np.cumsum(left) + left*(np.cumsum(right[::-1])[::-1]-right))/(n*np.sinh(m))


def coefficient(layers, k):
    # First column of the product of exact constant-cell transfer matrices.
    a, b = np.ones_like(k, dtype=complex), np.zeros_like(k, dtype=complex)
    for p, dx in layers:
        z = dx*np.sqrt(k*k-p*p+0j)
        c = np.cos(z)
        s = dx*np.sinc(z/np.pi)
        a, b = (c+1j*k*s)*a-p*s*b, (c-1j*k*s)*b-p*s*a
    return -b


def check(n):
    # R=4, h=1 on [0,1]. Two slope-2 blocks of width 1/8.
    s = (np.arange(n)+0.5)/n
    q = 2.0*((s < 0.125) | (s > 0.875))
    run = solve_ivp(slope_rate, (0, 16), q, method="DOP853",
                    rtol=1e-11, atol=1e-13, t_eval=[1, 4, 16])
    assert run.success
    k = np.array([0, 0.4, 1, 1.5, 2, 3.7, 4, 4.2, 6, 10, 23])
    worst = 0
    for t, p in zip(run.t, run.y.T):
        assert p.min() >= 0 and np.max(np.abs(p-p[::-1])) < 1e-9
        rhs = coefficient([(2, 0.125), (0, 0.75), (2, 0.125)], np.sqrt(k*k-t+0j))
        lhs = coefficient(((v, 1/n) for v in p), k)
        worst = max(worst, np.max(np.abs(lhs-rhs)/(1+np.abs(rhs))))
    print(f"cells={n:4d}  max scaled error={worst:.6e}  final mass={p.mean():.9f}")
    return worst


if __name__ == "__main__":
    print("Python", platform.python_version(), "NumPy", np.__version__,
          "SciPy", scipy.__version__, "SymPy", sy.__version__)
    algebra()
    errors = [check(n) for n in (64, 128, 256, 512, 1024)]
    assert all(x > 3*y for x, y in zip(errors, errors[1:]))
    assert errors[-1] < 5e-5
    print("finite diagnostics passed")
