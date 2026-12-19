"""PC-273. Integer verification of the 0.07868 outward-pointing certificate.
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
delta, alpha, beta = F('0.07868'), F('1.37'), F('5.6')
theta, tau = 225, 130
R, v, jx, jz = map(F, ('.46', '.28', '14.55', '5.08'))
pure = F('2.13')*delta**2*F('1.281')*F('.465')
price = delta/(2*alpha)
rho_values = [F('.304'), F('.333334')]
# In weighted inner products, divide the following integer result by cost.
cost = 414*586


def gram(x, y=None):
    if y is None:
        y = x
    return x.reshape(len(x), -1) @ y.reshape(len(y), -1).T


def wg(x, y=None):
    # (number, physical input, 11, 3, real/imaginary)
    if y is None:
        y = x
    return 586000*gram(x[:, 0], y[:, 0])+414000*gram(x[:, 1], y[:, 1])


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


def coefficients():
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
    tf3 = 3*m.copy()
    tf3[..., 0] -= trace(m)[:, None, None]*I3
    # k1 has four components, each a quadratic polynomial.
    k1 = wg(pv, j0)+collect(wg(j1, px).reshape(n, 4, n).transpose(0, 2, 1))
    # Pairing the linear trace with tr(Y V*V) is quartic.
    cy = collect(trace(l)[:, None, :, None, None, None]*y[None])
    cy = cy.sum(axis=1)
    # Represent the quadratic, cubic and quartic parts separately.
    a2 = rounded(gram(y, l), F(1, d**4))
    a2 -= rounded(wg(px), price/(cost*d**4))
    a2 -= rounded(gram(z), price*alpha**2/d**2)
    a2 -= rounded(I, pure+3*price*alpha**2)
    a3 = rounded(gram(y, bquad), F(1, d**4))
    a3 -= rounded(wg(px, pv), 2*price/(cost*d**4))
    ct = R*beta/6+price*((jx+jz)**2+theta+tau)*R**2/9
    a4 = -rounded(gram(tf3), ct/(9*d**4))
    a4 -= rounded(gram(trace(bquad)), R/(6*beta*d**6))
    a4 -= rounded(gram(k1), price/(theta*cost**2*d**6))
    a4 -= rounded(wg(pv), price*(1+jz**2/tau)/(cost*d**4))
    return a2, a3, a4, gram(cy, m), d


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


def test(k, a2, a3, a4, scalar, d):
    f = np.loadtxt(ROOT/f'factor{k}.csv', dtype=np.int64, delimiter=',')
    assert f.shape == (560, 560)
    assert max(abs(int(f.min())), abs(int(f.max())))**2*560 < 2**63
    g = (f@f.T).astype(object)
    assert type(g[0, 0]) is int and (10**8)**2 == grid
    cubic = a3-2*g[:n, n:]
    quartic = a4-rounded(scalar, rho_values[k]/d**6)-g[n:, n:]
    quartic += lift(a2-g[:n, :n]-(grid//100000)*I)
    r3 = residual(cubic, [(i,) for i in range(n)], pairs)
    r4 = residual(quartic, pairs, pairs)
    # Each underlying monomial vector has norm <= 1 on the unit sphere.
    # The coefficient truncations contribute < 10^-8 in total by counting:
    # four 32^2, two 32*528, and five 528^2 arrays.
    assert (4*n*n*n+2*n*p+5*p*p)*10**8 < grid
    assert isqrt(r3)+isqrt(r4)+2+grid//10**8 < grid//250000
    print('Endpoint', rho_values[k], 'sum of coefficient-norm errors below 1/250000.',
          'Grid ceilings', isqrt(r3)+1, isqrt(r4)+1, flush=True)


def run():
    assert F('2.13')**2 > F(9, 2)
    assert 1+v+eta < F('1.281')
    assert R**2*(1+2*v**2/9)+3*eta < F('.465')**2
    assert rho_values[0]*(3+v+2*eta) < 1 < rho_values[1]*(3-2*eta)
    assert F('.00001')-F('.000004')-300*eta > 0
    args = coefficients()
    for k in range(2):
        test(k, *args)
    print('Reference polynomial certified at 0.07868. Use limits.py for 0.07892.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O or -OO.')
    run()
