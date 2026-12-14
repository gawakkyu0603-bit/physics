"""Optional NumPy demonstration at the closed-ball boundary. Not a proof.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np
from certify import D, rows

table = np.asarray(rows())
A = np.diag(table[:, 1] + 1j*table[:, 2])
B = np.diag(table[:, 3] + 1j*table[:, 4])
X = np.eye(3)[table[:, 0]-1]*np.sqrt(table[:, 5:6]/D)
I = np.eye(3)
op = lambda x: np.linalg.norm(x, 2)
frob = np.linalg.norm
adj = lambda x: x.conj().T


def products(a, b):
    c = adj(a) @ b
    return np.array([adj(a) @ a, adj(b) @ b, (c+adj(c))/2, (c-adj(c))/(2j)])


h = products(A, B)
center = np.trace(adj(X) @ h @ X, axis1=1, axis2=2)/3
b = h-center[:, None, None]*np.eye(11)
# A real orthonormal basis in each trace-free Hermitian factor.
basis = [np.diag([1, -1, 0])/np.sqrt(2), np.diag([1, 1, -2])/np.sqrt(6)]
for i, j in [(0, 1), (0, 2), (1, 2)]:
    for u in [1, 1j]:
        m = np.zeros((3, 3), dtype=complex)
        m[i, j], m[j, i] = u, u.conjugate()
        basis.append(m/np.sqrt(2))
basis = np.array(basis)


def coordinates(y):
    return np.einsum("bij,aij->ab", basis.conj(), y).real.ravel()


# L* as 32 columns of a real-linear map, each stored as a complex array.
cols = np.array([2*m @ X @ v for m in b for v in basis])
flat = cols.reshape(32, -1)
gram = (flat.conj() @ flat.T).real
assert np.linalg.eigvalsh(gram)[0] > 36/25


def right(y):
    return np.einsum("a,aij->ij", np.linalg.solve(gram, coordinates(y)), cols)


def step(z, perturbed):
    w = X+z
    q = adj(w) @ w
    k = adj(w) @ (perturbed-center[:, None, None]*np.eye(11)) @ w
    c = np.trace(k, axis1=1, axis2=2)/np.trace(q)
    linear = adj(X) @ b @ z + adj(z) @ b @ X
    return -right(k-c[:, None, None]*q-linear)


d = 1/400
s = np.arange(11)
fourier = np.exp(2j*np.pi*np.outer(s, s)/11)/np.sqrt(11)
shift = np.roll(np.eye(11), 1, axis=0)
for name, e, f in [("Fourier/shift", d*fourier, d*shift),
                   ("two dense", d*fourier, d*shift @ adj(fourier))]:
    assert max(abs(op(e)-d), abs(op(f)-d)) < 1e-15
    a1, b1 = A+e, B+f
    assert frob(a1 @ b1-b1 @ a1) > 1e-6
    h1 = products(a1, b1)
    initial = frob(coordinates(adj(X) @ h1 @ X))
    z = np.zeros_like(X, dtype=complex)
    for j in range(1, 81):
        new = step(z, h1)
        assert frob(new) < 1/24 and frob(adj(X) @ new) < 1e-12
        change, z = frob(new-z), new
        if change < 1e-13:
            break
    frame = np.linalg.qr(X+z, mode="reduced")[0]
    residual = frob(coordinates(adj(frame) @ h1 @ frame))
    assert initial > 1e-6 and residual < 1e-11
    print(f"{name}: step {j}, ||Z||_F {frob(z):.6g}, residual {initial:.5g} -> {residual:.3g}")
