# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Yohtaro Soga
"""Maximum logarithmic coefficient from a given pure anchor over all rare signals."""

from itertools import combinations

import numpy as np
from scipy.linalg import null_space

from probe import rate, sectors


def sector_forms(psi, p):
    d = len(psi)
    n = d.bit_length() - 1
    labels = np.arange(d).reshape((2,) * n)
    tags1 = np.array([[np.sqrt(1-p), np.sqrt(p)],
                      [np.sqrt(1-p), -np.sqrt(p)]])
    tags = np.ones((1, 1))
    forms = np.zeros((n+1, d, d), dtype=complex)
    for k in range(n+1):
        if k:
            tags = np.kron(tags, tags1)
        for surv in combinations(range(n), k):
            lost = [j for j in range(n) if j not in surv]
            grid = labels.transpose((*surv, *lost)).reshape(2**k, -1)
            x = psi[grid]
            occupied = np.linalg.norm(x, axis=1) > 0
            # The surviving branch dephases through linearly independent tags.
            # Each occupied Bob word gives one independent environment vector.
            env = np.einsum('ij,ik->ijk', x[occupied], tags[occupied])
            env = env.reshape(sum(occupied), -1).T
            orth, _ = np.linalg.qr(env)
            for b, signal_indices in enumerate(grid):
                insert = np.kron(np.eye(len(signal_indices)), tags[b, :, None])
                v = orth.conj().T @ insert
                difference = v.conj().T @ v
                if occupied[b]:
                    difference -= np.eye(len(signal_indices))
                forms[k][np.ix_(signal_indices, signal_indices)] += difference
    return forms


def optimal(psi, forms, q):
    n = len(forms) - 1
    weights = [q**(n-k)*(1-q)**k for k in range(n+1)]
    form = np.tensordot(weights, forms, axes=1)
    assert np.linalg.norm(form @ psi) < 1e-10
    subspace = null_space(psi.conj()[None, :])
    eig, vec = np.linalg.eigh(subspace.conj().T @ form @ subspace)
    return eig[-1], subspace @ vec[:, -1]


def main():
    rng = np.random.default_rng(3306)
    # Target irregular support and complex phases. The anchor is pure. Every
    # possible rare direction is then optimized by one Hermitian eigenproblem.
    for n, count in [(2, 50), (3, 50), (4, 50), (5, 30)]:
        d = 2**n
        anchors = []
        for size in range(1, min(6,d)+1):
            for j in range(count//min(6,d)):
                support = rng.choice(d, size, replace=False)
                psi = np.zeros(d, dtype=complex)
                psi[support] = (rng.normal(size=size) + 1j*rng.normal(size=size))
                psi /= np.linalg.norm(psi)
                anchors.append(psi)
        for p in [0.05, 0.15, 0.25, 0.35, 0.45]:
            c = 1-2*p
            q = c*c/(1+c*c) + 0.001
            top = -1.
            for psi in anchors:
                val, direction = optimal(psi, sector_forms(psi,p), q)
                if val > top:
                    top = val
                    best = psi, direction
            # A finite-amplitude trial in the derivative-optimal pair is a
            # distinct test. The O(epsilon) term can matter when |top| is small.
            candidate = np.stack(best)
            eps = np.array([1e-3,1e-5,1e-7])
            scales = np.sqrt(np.column_stack([1-eps,eps]))[:, :, None]
            finite = rate(sectors(candidate[None]*scales,p),q)
            print(f'n={n} anchors={len(anchors)} p={p:.2f} q-g=.001 '
                  f'best_log_coefficient={top:.10g} '
                  f'Ic_eps_1e-3={finite[0]:.8g} '
                  f'Ic_eps_1e-5={finite[1]:.8g} Ic_eps_1e-7={finite[2]:.8g}',
                  flush=True)


if __name__ == '__main__':
    main()
