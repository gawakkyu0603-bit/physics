"""PC-91548. Independent floating-point diagnostic of the high-rotation formula.

Compute the two directional probabilities and joint time moments from the original
backward PDE, without the matching construction. This is not an interval proof.
"""
import sys
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
import scipy
from scipy import sparse as sp
from scipy.sparse.linalg import splu


def check(f, u, nu, N, M):
    # Orthonormal cosine Galerkin in angle. Shift the origin by pi.
    U = u * np.sqrt(nu)
    v = np.full(M, U / 2)
    v[0] = U / np.sqrt(2)
    drift = sp.diags((v, np.full(M + 1, f), v), (-1, 0, 1))
    # Chebyshev-Lobatto differentiation, x=+1 first.
    n = np.arange(N + 1)
    x = np.cos(np.pi*n/N)
    weights = (-1.) ** n
    weights[[0, -1]] *= .5
    D = weights[None, :] / weights[:, None] / (x[:, None] - x[None, :] + np.eye(N+1))
    D -= np.diag(D.sum(axis=1))
    D2 = D @ D
    I = sp.eye(M + 1, format="csr")
    interior = slice(1, -1)
    A = (sp.kron(I, D2[interior, interior]) + sp.kron(drift, D[interior, interior])
         - sp.kron(sp.diags(nu * np.arange(M + 1, dtype=float)**2), sp.eye(N - 1)))
    bc = (sp.kron(I[:, :1],
                  D2[interior, :][:, [0, -1]]) +
          sp.kron(drift.tocsr()[:, :1], D[interior, :][:, [0, -1]]))
    lu = splu(A.tocsc())
    P = lu.solve(-bc.toarray())
    J = lu.solve(-P)
    c = N // 2 - 1
    mp, mm = J[c] / P[c]
    assert abs(sum(P[c])-1) < 1e-7 and min(P[c]) > 0
    return nu * (mm - mp)


def coefficient(f, u):
    w = u**2 / 2
    D = 1 + w
    z = f / (2 * D)
    Ap = .5 * (1 / (z * np.tanh(z)) - 1 / np.sinh(z)**2)
    return f * (w * Ap + w**2 * (7 - 3*Ap) / 4) / D**3


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use standard Python execution to retain assertions")
    print("Python", sys.version.split()[0], "NumPy", np.__version__, "SciPy", scipy.__version__)
    print(" f      u     nu       predicted        N=128,M=16       N=192,M=22       rel.error")
    for f, u in ((2., .5), (2., np.sqrt(2)), (2., 4.), (5., 3.)):
        val = coefficient(f, u)
        errs = []
        for nu in (256, 1024, 4096, 16384):
            a = check(f, u, nu, 128, 16)
            b = check(f, u, nu, 192, 22)
            err = abs(b / val - 1)
            print(f"{f:2.0f}  {u:6.3f} {nu:6d}   {val:16.10g} {a:16.10g} {b:16.10g} {err:12.3e}", flush=True)
            errs.append(err)
        assert errs[-1] < .05 and errs[-1] < errs[0]

