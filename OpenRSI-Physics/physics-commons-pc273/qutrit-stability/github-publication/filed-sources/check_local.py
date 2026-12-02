"""Exact Tverberg data and a changed-code test at (two errors, n=11, k=3)."""

from fractions import Fraction

import numpy as np
from scipy.optimize import least_squares


LABELS = [(-1,-1,0,-2), (3,1,-1,0), (-2,3,3,3), (-3,-2,1,-2),
          (-3,1,0,2), (3,3,-2,-3), (1,-1,0,1), (-2,3,1,1), (0,-1,2,1),
          (-3,1,-3,-3), (0,-3,-1,2)]
GROUPS = [0]*3 + [1]*4 + [2]*4


def exact_solve(rows, rhs):
    aug = [[Fraction(i) for i in row] + [Fraction(y)] for row,y in zip(rows,rhs)]
    size = len(rows)
    for j in range(size):
        p = next(i for i in range(j,size) if aug[i][j])
        aug[j],aug[p] = aug[p],aug[j]
        lead = aug[j][j]
        aug[j] = [x/lead for x in aug[j]]
        for i, row in enumerate(aug):
            if i != j:
                fac = row[j]
                aug[i] = [x-fac*y for x,y in zip(row,aug[j])]
    return [row[-1] for row in aug]


def label_diagonals():
    return [(a*a+b*b, c*c+d*d, a*c+b*d, a*d-b*c) for a,b,c,d in LABELS]


def partition_weights(h):
    rows = []
    for i in (0,1):
        for l in range(5):
            rows.append([(1,*pt)[l] * ((g==i) - (g==2)) for pt,g in zip(h,GROUPS)])
    rows.append([int(g==0) for g in GROUPS])
    w = exact_solve(rows,[0]*10+[1])
    assert min(w)>0
    for g in range(3):
        assert sum(v for v,t in zip(w,GROUPS) if t==g)==1
    lam = [sum(v*pt[j] for v,pt,g in zip(w,h,GROUPS) if g==0) for j in range(4)]
    for j in range(4):
        for group in (1,2):
            assert sum(v*pt[j] for v,pt,g in zip(w,h,GROUPS) if g==group)==lam[j]
    return w,lam


def main():
    h = label_diagonals()
    w,lam = partition_weights(h)
    print("Weights:",", ".join(map(str,w)))
    print("Common coordinates:",", ".join(map(str,lam)))
    x = np.zeros((11,3),dtype=complex)
    x[np.arange(11),GROUPS] = np.sqrt([float(i) for i in w])
    generators = [np.diag(v) for v in np.asarray(h).T]

    def residual_on(z, hs):
        q,_ = np.linalg.qr(x + z)
        output = []
        for a in hs:
            c = q.conj().T @ a @ q
            output.extend([v.real-c[-1,-1].real for v in c.diagonal()[:-1]])
            for i,j in [(0,1),(0,2),(1,2)]:
                output.extend([c[i,j].real,c[i,j].imag])
        return np.asarray(output)

    # Use the linearly exact derivative of normalized-column compression at x:
    # on a scalar code the trace-free part only depends on horizontal z.
    jac = []
    for v in np.eye(33).reshape(33,11,3):
        for z in (v,1j*v):
            zz=z-x@(x.conj().T@z)
            col = []
            for a in generators:
                c=zz.conj().T@a@x + x.conj().T@a@zz
                col.extend([v.real-c[-1,-1].real for v in c.diagonal()[:-1]])
                for i,j in [(0,1),(0,2),(1,2)]:
                    col.extend([c[i,j].real,c[i,j].imag])
            jac.append(col)
    sig=np.linalg.svd(np.asarray(jac).T,compute_uv=False)
    assert len(sig)==32 and sig[-1]>.1
    print(f"Full real Jacobian rank 32; minimum singular value {sig[-1]:.7f}")

    rng = np.random.default_rng(2730311)
    errors = []
    for j in (0,2):
        diag = np.array([p[j]+1j*p[j+1] for p in LABELS])
        noise = rng.normal(size=(11,11))+1j*rng.normal(size=(11,11))
        errors.append(np.diag(diag) + .002*noise/np.linalg.norm(noise,ord=2))
    a,b = errors
    c=a.conj().T@b
    hs=[a.conj().T@a,b.conj().T@b,(c+c.conj().T)/2,(c-c.conj().T)/(2j)]
    residual = lambda z: residual_on(z[:33].reshape(11,3)+1j*z[33:].reshape(11,3),hs)
    init=np.zeros(66)
    fit=least_squares(residual,init,ftol=1e-13,xtol=1e-13,gtol=1e-13,max_nfev=180)
    assert np.linalg.norm(residual(fit.x))<1e-9
    print(f"Commutator norm after perturbation {np.linalg.norm(hs[0]@hs[1]-hs[1]@hs[0]):.6g}")
    print(f"Old code residual {np.linalg.norm(residual(init)):.6g}; refitted code residual {np.linalg.norm(residual(fit.x)):.5g}")

if __name__ == "__main__":
    main()
