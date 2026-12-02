"""Test the finite Bell-end proof against complex spectral mixtures in ranks 2,3,4."""
from math import log, sqrt

import numpy as np


rng = np.random.default_rng(351524)


def rand(shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def proj(v):
    return np.outer(v, v.conj())


def entropy(p):
    a = np.atleast_1d(p)
    a = a[a > 0]
    return -np.dot(a, np.log(a))


def g(x):
    y = sqrt(max(0., (1-x)*(1+x)))
    return entropy(np.array([(1+y)/2, (1-y)/2]))


def negativity(m):
    mt = m.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    return -2 * min(np.linalg.eigvalsh(mt)[0], 0.)


accepted = [0, 0, 0]
gaps, deterioration = [], []
worst_bound = 0.
for j in range(9000):
    # Choose the leading Schmidt imbalance independently of subleading rank and basis.
    x = 1 - 10**rng.uniform(-7, -1)
    delta = 10**rng.uniform(-7, -1.4)
    l = (1+sqrt(1-x*x))/2
    psi = np.array([sqrt(l), 0, 0, sqrt(1-l)])
    p = proj(psi)
    orth = np.array([[0, 1, 0, 0], [0, 0, 1, 0],
                     [sqrt(1-l), 0, 0, -sqrt(l)]]).T
    r = 1+j%3
    bmat = rand((3, r))
    omega = orth @ bmat @ bmat.conj().T @ orth.T
    omega /= np.trace(omega)
    rho = (1-delta)*p+delta*omega
    n = negativity(rho)
    eps = 1-n
    if eps > 1/16:
        continue
    assert delta <= (8/15)*eps and x >= 14/15
    q = 1.5*delta/eps
    b = x/(2+4*x)
    a = (2+x)/(2+4*x)
    sigma = (1-q)*np.diag([l, 0, 0, 1-l]) + q*(b*np.eye(4)+(a-b)*p)
    assert q <= .8 and negativity(sigma) <= 1e-13
    eig, vec = np.linalg.eigh(sigma)
    divergence = -entropy(np.linalg.eigvalsh(rho)) - np.dot(
        np.diag(vec.conj().T @ rho @ vec).real, np.log(eig))
    exact_gap = (divergence-g(n))/delta
    bound = 2-log(2)+log((2/3)*(43/7)*eps)+delta
    assert exact_gap <= bound+2e-7
    accepted[r-1] += 1
    gaps.append(exact_gap)
    deterioration.append(((1-delta)*g(x)-g(n))/delta)
    worst_bound = max(worst_bound, bound) if sum(accepted)>1 else bound

print("acceptance counts in ranks 2,3,4", accepted)
print("largest computed (trial D-g(n))/delta", max(gaps))
print("largest analytic bracket on tested states", worst_bound)
print("largest ((1-delta)g(x)-g(n))/delta", max(deterioration))
print("analytic bracket at 1/16", 2-log(2)+log(43/168)+1/30)
