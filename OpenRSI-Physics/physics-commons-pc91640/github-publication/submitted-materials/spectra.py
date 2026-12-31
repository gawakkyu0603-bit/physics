"""Independent numerical checks of the real quadratic forms. NumPy only."""
from itertools import product
import numpy as np


def directions(a):
    return np.stack(a + [1j*t for t in a])


def full():
    x, b, y, z = np.zeros((4, 2, 6))
    x[0, 0], x[1, 1] = 2, 1
    b[:, 2:4] = x[:, :2]
    y[0, 1], y[1, 4] = np.sqrt(3), np.sqrt(2)
    z[0, 3], z[0, 4], z[1, 5] = .7, .1, 1/np.sqrt(2)
    return [x/np.sqrt(5), b/np.sqrt(5), y/np.sqrt(5), z]


def bi():
    x, b, c, y, z = np.zeros((5, 5, 5))
    x[:2, :2] = np.diag([2, 1])/np.sqrt(5)
    b[:2, 2:4] = x[:2, :2]
    c[2:4, :2] = x[:2, :2]
    y[1, 4] = z[4, 1] = 1
    return [x, b, c, y, z]


def divided(s, f, df):
    out = np.empty((len(s), len(s)))
    for i, j in product(range(len(s)), repeat=2):
        a, b = s[i], s[j]
        if abs(a-b) <= 1.e-12:
            out[i,j] = df(a)
        else:
            out[i,j] = (f(a)-f(b))/(a-b)
    return out


def dilation(x):
    n, m = x.shape
    return np.block([[np.zeros((n,n)), x],
                     [x.conj().T, np.zeros((m,m))]])


def direct(basis, p, expected):
    x = np.kron(basis[0], basis[0])
    d, u = np.linalg.eigh(dilation(x))
    d[np.abs(d)<1.e-12] = 0
    q = np.sum(np.abs(d)**p)/2
    c = divided(d, lambda a: np.sign(a)*abs(a)**(p-1),
                lambda a: (p-1)*abs(a)**(p-2) if a else 0)
    mats = []
    for y, z in product(basis[1:], repeat=2):
        h = u.conj().T @ dilation(np.kron(y,z)) @ u
        if np.linalg.norm(h[d==0][:,d==0]) < 1.e-12:
            mats.append(h)
    a = np.stack(mats)
    # Dilation is real-linear, so recompute the imaginary perturbations.
    n = x.shape[0]
    sig = np.diag(np.where(np.arange(len(d))<n, 1, -1))
    h = np.concatenate((a, 1j*(u.conj().T @ sig @ u) @ a))
    h = (h*np.sqrt(c/2)).reshape(len(h),-1)
    gram = (h @ h.conj().T).real - q*np.eye(len(h))
    w = np.linalg.eigvalsh(gram)
    if np.min(w) < -1.e-10 or np.sum(w < 1.e-10) != expected:
        raise ArithmeticError(w)
    return (len(w), expected, w[expected])


def coupled(p):
    x, _, y, z = full()
    a = p/2
    s = a/(1-a)
    rho = np.kron(x @ x.T, x @ x.T)
    m = np.diag(rho)**(a-1)
    q = np.trace(rho @ np.diag(m))
    # Hessian of -v on directions normal to the product manifold, at M^0.
    k = divided(m, lambda t: -t**(-1-s), lambda t: (s+1)*t**(-2-s))
    h = [np.diag([1.,-4.])/np.sqrt(17), np.array([[0,1],[1,0]])/np.sqrt(2),
         np.array([[0,1j],[-1j,0]])/np.sqrt(2)]
    n = np.stack([np.kron(u,v) for u,v in product(h, repeat=2)])
    w = directions([np.kron(u,v) for u,v in product((y,z), repeat=2)])
    gram = np.einsum("air,bir,i->ab", w.conj(), w, m).real - q*np.eye(len(w))
    cross = np.einsum("aij,bjr,ir->ba", n, w, np.kron(x,x)).real
    normal = np.einsum("aij,bij,ij->ab", n, n.conj(), k).real/2
    o = np.block([[gram,cross], [cross.T,normal]])
    eig = np.linalg.eigvalsh(o)
    if np.min(eig) < 1.e-10:
        raise ArithmeticError(eig)
    return (len(eig), eig[0])


print("p  full(dim, null, gap)  both orientations(dim, null, gap)  joint(dim, gap)")
for p in [1.01, 1.25, 1.5, 1.75, 1.99]:
    print(f"{p:g}  (%d, %d, %.8g)  (%d, %d, %.8g)  (%d, %.8g)" %
          (*direct(full(),p,2), *direct(bi(),p,4), *coupled(p)))
