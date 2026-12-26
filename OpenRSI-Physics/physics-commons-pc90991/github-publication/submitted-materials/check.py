"""Deterministic cross-checks for PC-90991. Run python -B check.py."""
import platform
from math import pi, sqrt
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.special import eval_jacobi, eval_legendre, j0, j1, roots_legendre


def radial(n, m, s):
    k = (n - m) // 2
    return (n / k) * s**(m / 2) * (s - 1) * eval_jacobi(k - 1, 1, m, 2*s-1)


def coefficient_checks():
    largest = 0.0
    count = 0
    for n in range(2, 49):
        theta = np.arange(4*n+1) * (2*pi/(4*n+1))
        for s in (0.0, 0.02, 0.37, 0.73, 0.997, 1.0):
            u = np.arccos(sqrt(s)*np.cos(theta))
            q = 2*np.cos(n*u)
            a = (eval_legendre(n, 2*s-1)-eval_legendre(n-1, 2*s-1))/2
            largest = max(largest, abs(np.mean(q*q)-2-2*a))
            modes = np.fft.rfft(q)/len(q)
            for m in range(n % 2, n, 2):
                largest = max(largest, abs(modes[m]-radial(n, m, s)))
                count += 1
    print(f"angular coefficients ({count}) and squared means, max absolute error {largest:.3e}")
    assert largest < 1e-10


def corner_checks():
    largest = 0.0
    for y in (0.125, 0.7, 1., 1.9, 4., 12., 37.):
        integral = quad(j0, 0, 2*y, epsabs=2e-12)[0]
        v = quad(lambda a: a*(1-a)*j1(2*a*y), 0, 1, epsabs=1e-14)[0]
        largest = max(largest, abs(integral-2*j1(2*y)-4*y*y*v))
        assert integral > (y*y/16 if y <= 1 else (1+y**-2)/8)
    print(f"rim Bessel cancellation, max absolute error {largest:.3e}")
    assert largest < 1e-10


def profile_checks():
    # h = -a sin(phi) exp(i phi), so i*h = a(1-exp(2i phi))/2.
    # The Fourier expansion of exp(-iy^2 tan(phi/2)) in exp(-i phi)
    # begins exp(-y^2)*(1 + 2*y^2 z + (2*y^4-2*y^2)z^2 + ...).
    a = 0.4
    print("finite profile, max absolute error of rescaled q-block on tested modes")
    for n in (64, 125, 256, 511, 1024):
        # Gauss integrates the unweighted part. Midpoint cosine quadrature
        # integrates the perturbation, a trigonometric polynomial.
        t, wt = roots_legendre(n)
        s = (1+t)/2
        phi = pi*(np.arange(2*n+8)+0.5)/(2*n+8)
        r2 = np.cos(phi/2)**2
        shift = -a*np.sin(phi)**2*np.cos((n-1)*phi)*pi/len(phi)
        largest = 0.0
        tail = 0.0
        for m in range(n % 2, min(n-8, int(3*sqrt(n))), 2):
            u = m*m/n
            B = a/2*np.exp(-u)*np.array([1+2*u-2*u*u, -2*u, -1, 0, 0, 0, 0])
            indices = np.arange(4)
            basis = np.array([radial(n-2*j, m, s) for j in indices])
            lifted = np.array([radial(n-2*j, m, r2) for j in indices])
            delta = (lifted*(shift/(1-r2))) @ lifted.T
            target = B[indices[:, None]+indices[None, :]]
            diag = 4*(n-2*indices)/((n-2*indices)**2-m*m)
            gram = (basis*(wt/(2*(1-s)))) @ basis.T
            assert np.max(abs(gram-np.diag(diag))) < 1e-10
            largest = max(largest, np.max(abs((gram+delta)*n/4-target-np.eye(4))))
            tail = max(tail, np.max(abs(delta[3]))*n/4)
        print(f"n={n:4d}   block {largest:.6e}   vanishing perturbation row {tail:.3e}")
        assert tail < 1e-9
    assert largest < 0.05


def projection_checks():
    # Compute the full projection via shifted Chebyshev polynomials in each frequency.
    # Check against the complete q, R Gram matrix and the truncated matrix.
    a = 0.4
    largest = 0.
    for n in range(6, 17):
        phi = pi*(np.arange(8*n)+0.5)/(8*n)
        r2 = np.cos(phi/2)**2
        shift = -a*np.sin(phi)**2*np.cos((n-1)*phi)*pi/len(phi)
        t, wt = roots_legendre(n)
        s = np.r_[(1+t)/2, r2, 1.]
        d = 1-s[:-1]
        weights = 0.04*np.r_[wt/2, shift]/d
        weights = np.r_[weights, 1-weights.sum()]
        for m in range(n % 2, n, 2):
            k = (n-m)//2
            q = np.array([radial(n-2*j, m, s) for j in range(k)])
            last = s**(m/2)*eval_jacobi(k-1, 0, m, 2*s-1)
            # Shifted Chebyshev powers span exactly the monomial trial space.
            basis = np.polynomial.chebyshev.chebvander(2*s-1, k-1).T * s**(m/2)
            for test in (basis, np.vstack((q[1:], last)), np.vstack((q[1:3], last))):
                rhs = test @ (weights*q[0])
                loss = rhs @ np.linalg.solve((test*weights) @ test.T, rhs)
                if test is basis:
                    reference = loss
                else:
                    largest = max(largest, abs(reference-loss))
    print(f"direct projection vs full and reduced Jacobi bases, max error {largest:.3e}")
    assert largest < 1e-10


if __name__ == "__main__":
    print(f"Python {platform.python_version()}  NumPy {np.__version__}  SciPy {scipy.__version__}")
    coefficient_checks()
    corner_checks()
    profile_checks()
    projection_checks()
    print("Checks passed. Finite floating-point tests only.")
