"""Optional numerical cross-check of the scalar reduction and (5).

Uses NumPy and SciPy. No numerical propagation is required by proof.md.
Tests either sign of the tilt, including moderate tilts outside the theorem,
to check the gamma-dependent terms without losing them to roundoff.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root


def test(mu, slope, gamma, guess):
    alpha, beta = np.sqrt((1+gamma)/2), np.sqrt((1-gamma)/2)
    s = np.sqrt(1-gamma*gamma)

    def V(x):
        return mu + slope*(x-0.5)

    def mass(x, y, z):
        a, b = y
        v = V(x)
        return np.array([(z+gamma*v)*a+s*v*b, s*v*a-(z+gamma*v)*b])*(-0.5j)

    def solve(rhs, initial, z):
        out = solve_ivp(rhs, [0, 1], np.array(initial, complex), args=(z,),
                        rtol=3e-13, atol=1e-14, method="DOP853")
        assert out.success
        return out.y[:, -1]

    def final(z):
        return solve(mass, [1, 0], z)

    def mismatch(parts):
        a, b = final(complex(*parts))
        h = alpha*a+beta*b
        return [h.real, h.imag]

    result = root(mismatch, [guess.real, guess.imag], tol=3e-12)
    assert np.linalg.norm(mismatch(result.x)) < 1e-10
    z = complex(*result.x)
    xi, eta = z.real, z.imag
    a1, b1 = final(z)

    def scalar(x, y, z):
        b, db, integral = y
        v = V(x)
        q = (z*z+2*gamma*z*v+v*v)/4 + 0.5j*z*slope/v
        weight = eta*(xi/v+gamma)+xi*slope/v**2
        return [db, slope*db/v-q*b, weight*abs(b)**2]

    b, db, integral = solve(scalar, [0, -0.5j*s*V(0), 0], z)
    errors = [
        abs(b-b1),
        abs(db-mass(1, [a1, b1], z)[1]),
        abs(db-0.5j*(z+V(1))*b),
        abs(1+xi/V(1)+integral/abs(b)**2),
    ]
    print(f"mu={mu:5.2f} gamma={gamma:6.3f} root={z:16.9f} "
          f"max residual={max(errors):.3g}")
    assert max(errors) < 1e-9


for j, (mu, slope) in enumerate([(2.32, .81), (6.4, -1.), (11.1, .33)]):
    for gamma in (0., -.025, .036):
        test(mu, slope, gamma, -mu+0.03j)

