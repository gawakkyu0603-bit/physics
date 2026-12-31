"""Finite spectral cross-checks for the IFJK note. NumPy and Python 3."""
from itertools import product
import numpy as np

def require(ok):
    if not ok:
        raise ArithmeticError("spectral comparison failed")

masks = np.array([[(m>>j)&1 for j in range(4)] for m in range(1,16)])
choices = np.array([x for x in product(range(15),repeat=4)
                    if np.prod(masks[list(x)].sum(axis=1)) == 16])
require(len(choices) == 3120)
counts = {(2,2,2):0, (2,3,3):0, (2,2,3):0}
angles = (1,1j,-1,-1j)
for a,b,c,d,e in product(angles,repeat=5):
    B = np.array([np.eye(4), np.array([[1,1,1,1],[1,1,-1,-1],
                                      [1,-1,a,-a],[1,-1,-a,a]])/2,
                  np.array([[1,1,1,1],[b,-b,c,-c],[-1,-1,1,1],
                            [b,-b,-c,c]])/2,
                  np.array([[1,1,1,1],[d,-d,e,-e],[d,-d,-e,e],
                            [-1,-1,1,1]])/2])
    P = np.einsum('bix,bjx,mx->bmij', B, B.conj(), masks)
    G = 4*np.eye(4) - sum(P[k,choices[:,k]] for k in range(4))
    vals = np.linalg.eigvalsh(G)
    require(vals.min() > -1e-11)
    zeros = vals[vals[:,0]<1e-10]
    A,C,D,E,F = [int(z.imag==0) for z in (a,b,c,d,e)]
    n = [(C+D)*(E+F), 4*(C*D*E*F+A*(C*D+E*F)),
         2*int(A+C+D+E+F==0)]
    require(len(zeros)==sum(n))
    for key,num in zip(counts,n):
        freq = np.sum(np.abs(zeros[:,1:]-key).max(axis=1)<1e-10)
        require(freq==num)
        counts[key] += int(freq)
print("Phase tuples: 1024. Support choices per tuple:",len(choices))
print("Singular cases by positive eigenvalues:",counts)
rng=np.random.default_rng(91617)
for i in range(32):
    U = np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))[0]
    s = np.sort(rng.dirichlet(np.ones(4)))[::-1]
    H = G[rng.integers(len(G))]
    mu,V = np.linalg.eigh(H)
    def mean(W):
        return np.trace(H @ (W*s) @ W.conj().T).real
    require(abs(mean(V)-mu@s)<1e-11 and mean(U)>mu@s-1e-11)
print("32 eigenvector comparisons passed. Numerical diagnostics only.")
