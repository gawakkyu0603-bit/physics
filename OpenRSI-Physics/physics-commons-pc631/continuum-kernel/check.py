"""Independent numerical checks of the projected kernel and the Green--Kubo identity."""

from fractions import Fraction
from math import pi, sqrt

import numpy as np
from scipy.linalg import eigh, null_space, solve
from scipy.special import zeta


def cosine_modes(points, cutoff):
    return np.cos(pi*np.outer(points, np.arange(1, cutoff+1)))


def parity_kernel(points, cutoff):
    modes = np.arange(1, cutoff+1)
    weights = (pi*modes)**-1.5
    cosine = cosine_modes(points, cutoff)
    odd = modes % 2 == 1
    even_values = cosine[:, ~odd]-1
    odd_values = cosine[:, odd]
    factors = weights[odd]
    means = odd_values @ factors / factors.sum()
    centered = odd_values-means[:, None]
    return 2*((even_values*weights[~odd]) @ even_values.T
              + (centered*factors) @ centered.T)


def independent_kernel(points, cutoff):
    # A constrained Galerkin solve in an orthonormal basis including the
    # zero-energy constant. Neither the parity split nor its formula is used.
    modes = np.arange(cutoff+1)
    values = np.column_stack([np.ones(len(points)), sqrt(2)*cosine_modes(points, cutoff)])
    endpoints = np.vstack([np.sqrt(2)*np.ones(cutoff+1), np.sqrt(2)*(-1.)**modes])
    endpoints[:, 0] = 1
    sub = null_space(endpoints)
    diagonal = (pi*modes)**1.5
    energy = sub.T @ (diagonal[:, None]*sub)
    ev = values @ sub
    return ev @ solve(energy, ev.T, assume_a='pos')


def exact_value(x, y):
    def c(t):
        # Sum each residue class in the periodic cosine sequence analytically.
        period = 2*t.denominator
        residues = np.arange(1, period+1)
        cosines = np.cos(pi*residues*float(t))
        return (cosines @ zeta(1.5, residues/period))/(pi*period)**1.5

    def d(t):
        return c(2*t) / sqrt(8)

    x, y = Fraction.from_float(float(x)), Fraction.from_float(float(y))
    origin = Fraction(0)
    bx, by, b0 = c(x)-d(x), c(y)-d(y), c(origin)-d(origin)
    return float(c(x-y)+c(x+y)-2*d(x)-2*d(y)+2*d(origin)-2*bx*by/b0)


def check_kernel():
    points = np.array([0., .125, .25, .375, .5, .75, .875, 1.])
    ref = np.array([[exact_value(x, y) for y in points] for x in points])
    previous = np.zeros_like(ref)
    for cutoff in (10, 40, 100):
        approx = parity_kernel(points, cutoff)
        independent = independent_kernel(points, cutoff)
        solve_diff = abs(approx-independent).max()
        error = abs(approx-ref).max()
        bound = 16/(pi**1.5*sqrt(cutoff))
        assert solve_diff < 5e-13 and error < bound
        assert max(abs(approx[0]).max(), abs(approx[-1]).max()) < 5e-15
        assert np.linalg.eigvalsh(approx-previous).min() > -1e-13
        assert np.linalg.eigvalsh(ref-approx).min() > -1e-13
        print(f'kernel M={cutoff:3d} independent={solve_diff:.2e} '
              f'grid error={error:.7f} bound={bound:.7f}')
        previous = approx
    print(f'G(1/4,3/4)={ref[2,5]:.12f} G(1/2,1/2)={ref[4,4]:.12f}')

    # Test the bilinear identity directly by quadrature with a smooth forcing
    # and a mixed-parity test function in the exact Galerkin subspace.
    nodes, weights = np.polynomial.legendre.leggauss(100)
    nodes, weights = (1+nodes)/2, weights/2
    f = (1+nodes)*np.exp(-nodes/4)
    v = (1-np.cos(2*pi*nodes)) + .3*(np.cos(pi*nodes)-np.cos(5*pi*nodes))
    cutoff = 30
    u = parity_kernel(nodes, cutoff) @ (weights*f)
    modes = np.arange(1, cutoff+1)
    modes_at_nodes = sqrt(2)*cosine_modes(nodes, cutoff)
    u_hat = modes_at_nodes.T @ (weights*u)
    v_hat = modes_at_nodes.T @ (weights*v)
    weak_residual = abs(np.dot((pi*modes)**1.5*u_hat, v_hat) - (weights*f)@v)
    assert weak_residual < 4e-11
    print(f'weak quadrature residual={weak_residual:.2e} '
          f'integrated continuum kernel={2*zeta(1.5)/(2*pi)**1.5:.12f}')

    # Independent exact check for the ordinary-power counterpart at beta=1.
    modes = np.arange(1, 50001)
    x, y = .25, .75
    w = (pi*modes)**-2.
    odd = modes % 2 == 1
    cx, cy = np.cos(pi*modes*x), np.cos(pi*modes*y)
    brownian = 2*(w[~odd] @ ((cx[~odd]-1)*(cy[~odd]-1))
                  + w[odd] @ (cx[odd]*cy[odd])
                  - (w[odd]@cx[odd])*(w[odd]@cy[odd])/sum(w[odd]))
    assert abs(brownian-(min(x,y)-x*y)) < 8/(pi*pi*50000)
    print(f'ordinary power G_M(1/4,3/4)={brownian:.9f} exact=0.062500000')


def check_green_kubo():
    count = 80
    modes = np.arange(1, 2*count, 2)
    lam = (pi*modes)**2
    # Derive all eigenvectors from a direct orthogonal nullspace compression.
    sub = null_space(np.ones((1, count)))
    for beta in (.501, .62, .75, 1., 1.3, 1.49):
        d = lam**beta
        ev, u = eigh(sub.T @ (d[:, None]*sub))
        chi = sub @ u
        t = lam**(beta-1)
        spectral = sum((chi.T @ t)**2/ev)
        a = sum(t*t/d)
        b = sum(1/lam)
        s = sum(1/d)
        finite = 8*(a-spectral)
        target = 8*b*b/s
        assert abs(finite-target) < 1e-8*max(1, abs(target))
        si = (1-2**(-2*beta))*zeta(2*beta)/pi**(2*beta)
        limit = 1/(8*si)
        m = 2*count-1
        bound = (2/(s*pi**2*m)
                 + 1/(8*si*s*pi**(2*beta)*(2*beta-1)*m**(2*beta-1)))
        assert abs(target-limit) <= bound
        assert np.all(d[:-1] < ev) and np.all(ev < d[1:])
        print(f'GK beta={beta:.3f} finite err={abs(finite-target):.2e} '
              f'finite={target:.9f} infinite={limit:.9f} bound={bound:.3g}')


if __name__ == '__main__':
    check_kernel()
    check_green_kubo()
