"""Independent second-order check of the separated-support identity.

The stationary covariance is solved in independent position and momentum
coordinates using the full jump map. Tests then use the momentum/strain
representation and the one-particle drift in the proposed proof.
"""
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve


def check(n, stiffness, friction, jump_rate):
    # Independent variables ordered as p followed by q.
    size = 2 * n
    eye = sp.eye(n, format="csr")
    springs = sp.diags([1, -2, 1], [-1, 0, 1], shape=(n, n), dtype=float, format="csr")
    end = np.zeros(n)
    end[[0, -1]] = friction
    drift = sp.bmat([[-sp.diags(end), stiffness * springs], [eye, None]], format="csr")
    ident = sp.eye(size, format="csr")
    level2 = sp.kron(drift, ident) + sp.kron(ident, drift)
    eye2 = sp.eye(size * size, format="csr")
    for k in range(n - 1):
        perm = np.arange(size)
        perm[k], perm[k + 1] = k + 1, k
        swap = ident[perm]
        level2 += jump_rate * (sp.kron(swap, swap, format="csr") - eye2)
    noise = np.zeros((size, size))
    noise[0, 0], noise[n - 1, n - 1] = 2 * friction, -2 * friction
    response = spsolve(level2.tocsc(), -noise.ravel()).reshape((size, size))
    # Stretch includes both end bonds. r[b] is the bond q[b+1]-q[b]
    # in one-based physical site labels, with q[0]=q[n+1]=0.
    grad = np.diff(np.pad(np.eye(n), ((1, 1), (0, 0))), axis=0) * np.sqrt(stiffness)
    to_energy = sp.block_diag([eye, grad], format="csr")
    dmat = np.asarray(to_energy @ response @ to_energy.T)
    lap = springs.toarray()
    lap[0, 0] = lap[-1, -1] = -1  # momentum exchange chain has degree 1 at ends
    avg = np.block([[jump_rate * lap - np.diag(end), -grad.T],
                    [grad, np.zeros((n + 1, n + 1))]])
    defect = avg @ dmat + dmat @ avg.T
    # Both the physical p_i and r_i are tested at the same published site i.
    left, right = n // 4, (5 * n) // 8
    rows, cols = [left - 1, n + left], [right - 1, n + right]
    far = np.ix_(rows, cols)
    largest_far = 0.
    for i in range(2, n):
        for j in range(2, n):
            if abs(i - j) >= 2:
                entries = defect[np.ix_([i - 1, n + i], [j - 1, n + j])]
                largest_far = max(largest_far, np.max(np.abs(entries)))
    print(f"{n:2d} {stiffness:4.2f} {friction:4.2f} {jump_rate:4.2f} "
          f"{largest_far:.3e} {np.max(np.abs(dmat[far])):.5e} "
          f"{np.linalg.norm(dmat, 2):.6f}")
    assert largest_far < 1e-10
    assert np.linalg.norm(dmat, 2) <= 1 + 1e-10


if __name__ == "__main__":
    print(" N    K  lam  gam    max_defect   max_block   opnorm_D")
    for params in [(12, 1., 1., 1.), (24, 1., 1., 1.), (40, 1., 1., 1.),
                   (28, .4, .03, 2.), (28, 4., 8., .08)]:
        check(*params)
