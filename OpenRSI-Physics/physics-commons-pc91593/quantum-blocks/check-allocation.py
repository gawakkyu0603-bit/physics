"""Finite tests for allocation.md and the quantum example in mixed.md."""
from itertools import product
from math import sqrt
import numpy as np

# A commutative test of the norm inequality, not an SDP solver.
# a(x)=max |x_i|, b(x)=max w_i|x_i|, w_i>=1. On products
# the weights multiply. The dual support function is explicit.
def amp(f, w, k):
    return sum(abs(x)*min(1, 2.0**(k/2)/y) for x,y in zip(f,w))

n = 0
for a,b,c in product(range(1,7), repeat=3):
    f, w = (a,-b,c), (1,2**(b/2),2**(a/2))
    g, v = (b,c), (2**(c/2),2**(b/3))
    for k in range(13):
        best = max(amp(f,w,i)*amp(g,v,k-i) for i in range(k+1))
        joint = amp(np.kron(f,g),np.kron(w,v),k)
        assert best <= joint+1e-10
        assert joint <= (1+(1+sqrt(2))*k)*best + 1e-10
        n += 1
print("Weighted diagonal product tests:",n)

I = np.eye(2)
H = np.array([[1,1],[1,-1]])/sqrt(2)
u = np.sqrt(np.array([2/3,0,0,1/3]))
omega = 3*np.outer(u,u)/4 + np.eye(4)/16
def pure(rho):
    lam, vec = np.linalg.eigh(rho)
    z = vec @ np.diag(np.sqrt(lam))
    assert np.allclose(z@z.T,rho)
    return z.reshape(2,2,4)

bob = []
for U in (I,H):
    V = np.kron(I,U)
    eta = V@omega@V.T
    phi = pure(eta)
    pt = eta.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    assert abs(np.linalg.eigvalsh(pt)[0] - (1/16 - sqrt(2)/4)) < 1e-12
    # Full order R_L, B, C_L, R_S, C_S
    theta = np.kron(np.outer(phi.ravel(),phi.ravel()),omega)
    assert np.linalg.matrix_rank(theta, tol=1e-10)==4
    trc = np.einsum("abcdefgche->abdfgh",theta.reshape((2,2,4,2,2)*2))
    assert np.allclose(trc.reshape(8,8),np.kron(eta,np.diag([5/8,3/8])))
    sigma = np.einsum("abad->bd",eta.reshape(2,2,2,2))
    assert np.allclose(np.linalg.eigvalsh(sigma),[3/8,5/8])
    bob.append(sigma)
assert np.linalg.norm(bob[0]@bob[1]-bob[1]@bob[0])>1e-3
print("Mixed example: rank 8, two entangled conditionals, noncommuting Bob inputs confirmed")
