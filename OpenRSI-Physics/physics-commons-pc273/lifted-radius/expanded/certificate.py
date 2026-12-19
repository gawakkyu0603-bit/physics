"""PC-273. Integer verification of the lifted outward-pointing certificate.
Run python -B certificate.py with NumPy installed. No optimizer is used.
SPDX-License-Identifier: Apache-2.0
"""
import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import isqrt
from pathlib import Path
import numpy as np
from sites import SITES

ROOT = Path(__file__).resolve().parent
n = 32
pairs = list(combinations_with_replacement(range(n), 2))
ii, jj = np.triu_indices(n)
p = len(pairs)
assert list(zip(ii, jj)) == pairs and p == 528
I = np.eye(n, dtype=int).astype(object)
I3 = np.eye(3, dtype=int).astype(object)
# All non-index arithmetic below uses unbounded Python integers, except
# for one product of small signed integers with an explicit overflow guard.
grid = 10**16
eta = F('1e-8')
params = json.loads((ROOT/'parameters.json').read_text(encoding='ascii'))
t, delta, price, beta, q, tau, R, v, jx, jz, cross, lo = map(F, params)
rho_values = [lo, F('.333334')]
weight = t*1000
assert weight.denominator == 1
weight = int(weight)
cost = weight*(1000-weight)


def gram(x, y=None):
    if y is None:
        y = x
    return x.reshape(len(x), -1) @ y.reshape(len(y), -1).T


def wg(x, y=None):
    # (number, physical input, 11, 3, real/imaginary)
    if y is None:
        y = x
    return 1000*((1000-weight)*gram(x[:, 0], y[:, 0])+weight*gram(x[:, 1], y[:, 1]))


def adj(x):
    return x.swapaxes(-3, -2)*[1, -1]


def mat(x, y):
    a, b = x[..., 0], x[..., 1]
    c, d = y[..., 0], y[..., 1]
    return np.stack((a@c-b@d, a@d+b@c), axis=-1)


def mul_i(x):
    return np.stack((-x[..., 1], x[..., 0]), axis=-1)


def diagmul(m, x):
    return x*m[:, 0, None, None]+mul_i(x)*m[:, 1, None, None]


def phys(x, y):
    a = diagmul(sites[:, :2], x)
    b = diagmul(sites[:, 2:], x)
    z, w = y[..., 2, :, :, :], mul_i(y[..., 3, :, :, :])
    return np.stack((2*mat(a, y[..., 0, :, :, :])+mat(b, z-w),
                     2*mat(b, y[..., 1, :, :, :])+mat(a, z+w)), axis=-4)


def trace(x):
    return np.trace(x[..., 0], axis1=-2, axis2=-1)


def collect(x):
    # Coefficients on u_i*u_j, i <= j, without square-root factors.
    return x[ii, jj]+x[jj, ii]*((ii != jj).astype(int).astype(object)
                               .reshape((p,)+(1,)*(x.ndim-2)))


def positive(a):
    """Conservative integer Schur test. Each rounding loss is covered
    by subtracting a diagonal matrix larger than the error in row sum.
    """
    assert np.array_equal(a, a.T)
    while len(a):
        z = a[0, 0]
        assert type(z) is int and z > 0
        a = a[1:, 1:] - ((a[1:, :1] @ a[:1, 1:])//z)
        ids = np.arange(len(a))
        a[ids, ids] -= len(a)


def below(a, cap):
    positive(cap.numerator*np.eye(len(a), dtype=int).astype(object)-cap.denominator*a)


def at_most(x, limit):
    assert sum(k*k for k in x.flat) <= limit**2


def rounded(x, coeff):
    # One truncation per entry, always with absolute error < 1/grid.
    assert type(x.flat[0]) is int
    return (x*(grid*coeff.numerator))//coeff.denominator


def load():
    t = json.loads((ROOT/'frame.json').read_text(encoding='ascii'))
    d = t['D']
    assert d == 10**12
    def read(k, shape):
        z = np.asarray(t[k], dtype=object).reshape(shape)
        assert all(type(u) is int for u in z.flat)
        return z
    x = read('X', (11, 3))
    x = np.stack((x, x*0), axis=-1)
    lam = read('lam', (4,))
    y = np.stack([read(k, (n, 4, 3, 3)) for k in ['Yre', 'Yim']], axis=-1)
    z = np.stack([read(k, (n, 11, 3)) for k in ['Vre', 'Vim']], axis=-1)
    assert np.array_equal(adj(y), y) and not trace(y).any()
    return d, x, lam, y, z


sites = np.asarray(SITES, dtype=object)
labels = np.asarray([[x*x+y*y, u*u+w*w, x*u+y*w, x*w-y*u]
                     for x, y, u, w in SITES], dtype=object)


def auxiliary(z, y, d):
    # H_ij,k is symmetric in i,j. Correct its fully symmetric part
    # so contraction of the resulting quadratic lift gives m exactly.
    packed = np.loadtxt(ROOT/'lift.csv', dtype=np.int64, delimiter=',')
    assert packed.shape == (528, 128)
    h = np.empty((n,n,n,4), dtype=object)
    h[ii,jj] = h[jj,ii] = packed.astype(object).reshape(p,n,4)
    h *= 2*d**3//10**10
    m = mat(adj(z)[:, None], z[None])
    T = gram((m+m.swapaxes(0,1)).reshape(n*n,-1), y.reshape(128,-1))
    z0 = T.reshape(n,n,n,4)-h
    U = 3*h+z0+z0.transpose(1,2,0,3)+z0.transpose(2,0,1,3)
    assert np.array_equal(U,U.swapaxes(0,1))
    return collect(U)  # denominator 6*d**3


def coefficients(radius=delta):
    d, x, lam, y, z = load()
    b = (d*labels-lam).T
    assert max(abs(b).flat) <= 24*d
    b = b[:, :, None, None]
    x0 = mat(adj(x), x)
    x0[..., 0] -= d**2*I3
    x1 = mat(adj(x), z)
    at_most(x0, eta*d**2/2)
    at_most(x1, eta*d**2/4)
    at_most(mat(adj(x), b*x), eta*d**3)
    below(gram(y), R**2*d**2)
    positive(gram(y))  # proves that the 32 test directions form a basis
    below(gram(z), v*d**2)
    basis = np.eye(4, dtype=int).astype(object)[:, :, None, None]*I3
    basis = np.stack((basis, basis*0), axis=-1)
    j0 = phys(x, basis)
    j1 = phys(z[:, None], basis[None]).reshape(n*4, 2, 11, 3, 2)
    below(wg(j0), jx**2*d**2*cost)
    below(wg(j1), jz**2*d**2*cost)
    px = phys(x, y)
    pv = collect(phys(z[:, None], y[None]))
    at_most(wg(px, j0), eta*d**3*cost)
    print('Basis, frame, horizontal error and four norm bounds passed.', flush=True)

    l = mat(adj(x), b*z[:, None])
    l += adj(l)
    m = collect(mat(adj(z)[:, None], z[None]))
    bquad = collect(mat(adj(z)[:, None, None], b*z[None, :, None]))
    lifted = auxiliary(z, y, d)
    # k1 has four components, each a quadratic polynomial.
    k1 = wg(pv, j0)+collect(wg(j1, px).reshape(n, 4, n).transpose(0, 2, 1))
    # Pairing the linear trace with tr(Y V*V) is quartic.
    cy = collect(trace(l)[:, None, :, None, None, None]*y[None])
    cy = cy.sum(axis=1)
    # Represent the quadratic, cubic and quartic parts separately.
    a2 = rounded(gram(y, l), F(1, d**4))
    a2 -= rounded(wg(px), price/(cost*d**4))
    pure = cross*radius**2/2
    g = radius**2/(4*price)
    a2 -= rounded(gram(z), (g+pure*q*(2+v))/d**2)
    a2 -= rounded(I, pure*q*(3+6*eta)+3*g)
    a2 -= rounded(gram(y[:, 2:]), pure/(q*d**2))
    a3 = rounded(gram(y, bquad), F(1, d**4))
    a3 -= rounded(wg(px, pv), 2*price/(cost*d**4))
    ct = beta/(6*R)+price*(jx+jz)**2/9
    a4 = -rounded(gram(lifted), ct/(6*d**3)**2)
    scale = cost*price.denominator
    joint = scale*trace(bquad)-2*price.numerator*k1
    a4 -= rounded(gram(joint), R/(6*beta*(scale*d**3)**2))
    a4 -= rounded(wg(pv), price/(cost*d**4))
    # K_{ia}=<j_{V_i}(e_a),p_V>_*. The augmented square is
    # evaluated separately at each endpoint.
    K = wg(pv, j1)
    return a2, a3, a4, gram(cy, m), d, lifted.reshape(p,128), K


def lift(a):
    # Multiply a quadratic by sum u_i^2.
    c = np.zeros((p, p), dtype=object)
    c[np.flatnonzero(ii == jj)[:, None], np.arange(p)] = collect(a)[None, :]
    return c


def residual(a, left, right):
    # Combine every occurrence of the same commuting monomial.
    terms = defaultdict(int)
    for row, u in zip(a, left):
        for val, v1 in zip(row, right):
            terms[tuple(sorted(u+v1))] += val
    return sum(x*x for x in terms.values())


def test(k, a2, a3, a4, scalar, d, lifted, K):
    f = np.loadtxt(ROOT/f'factor{k}.csv', dtype=np.int64, delimiter=',')
    assert f.shape == (560, 560)
    assert max(abs(int(f.min())), abs(int(f.max())))**2*560 < 2**63
    g = (f@f.T).astype(object)
    assert type(g[0, 0]) is int and (10**8)**2 == grid
    cubic = a3-2*g[:n, n:]
    quartic = a4-rounded(scalar, rho_values[k]/d**6)-g[n:, n:]
    ts = tau*rho_values[k]
    U = cost*ts.numerator*lifted - (6*ts.denominator)*K
    den = 6*cost*ts.denominator*d**3
    quartic -= rounded(gram(U), price/(2*tau*den**2))
    quartic += lift(a2-g[:n, :n]-(grid//100000)*I)
    r3 = residual(cubic, [(i,) for i in range(n)], pairs)
    r4 = residual(quartic, pairs, pairs)
    # Each underlying monomial vector has norm <= 1 on the unit sphere.
    # The coefficient truncations contribute < 10^-8 in total by counting:
    # five 32^2, two 32*528, and five 528^2 arrays.
    assert (5*n*n*n+2*n*p+5*p*p)*10**8 < grid
    assert isqrt(r3)+isqrt(r4)+2+grid//10**8 < grid//250000
    print('Endpoint', rho_values[k], 'sum of coefficient-norm errors below 1/250000.',
          'Grid ceilings', isqrt(r3)+1, isqrt(r4)+1, flush=True)


def run():
    assert F('.35') < t < F('.65') and 0 < price <= F('.04')
    assert 0 < beta and 0 < q and 0 < tau <= 1200 and 0 < delta < F('.1')
    assert 0 < R <= F('.65') and 0 < v <= F('.8')
    assert 0 < jx <= 16 and 0 < jz <= 10
    assert F('.817')**2 > F(2,3) and 1 < cross <= F('1.1')
    assert 1+3*((F('.817')*v+eta)/(3+v-2*eta))**2 < cross**2
    assert 2*(2+v)+eta < 6
    assert min(t,1-t)*(1-eta)/(4*price) > (1+v+eta)*cross*R
    assert 0 < rho_values[0]*(3+v+2*eta) < 1 < rho_values[1]*(3-2*eta)
    assert delta**2 < 2*price
    assert F('.00001')-F('.000004')-300*eta > 0
    args = coefficients()
    for k in range(2):
        test(k, *args)
    print('Lifted lower polynomial certified at',delta)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O or -OO.')
    run()
