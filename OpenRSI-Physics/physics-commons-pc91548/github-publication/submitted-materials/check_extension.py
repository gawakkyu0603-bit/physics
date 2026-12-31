"""Numerical consistency checks of the three regimes in extension.md.

A cosine projection gives a quadratic spatial eigenvalue problem. We keep all
spatial modes of that projection and differentiate them at zero killing. No
half-strip constants or asymptotic mode truncations enter the two-wall solve.
The values are floating-point diagnostics only.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys
import numpy as np
import scipy
from scipy.linalg import eig, eigh_tridiagonal
from scipy.optimize import brentq


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def bulk(alpha, u, M=60):
    # Largest eigenvalue of angular Laplacian + p*u*cos, and its derivative.
    diag = -np.arange(M+1, dtype=float)**2
    off = np.full(M, u/2.)
    off[0] *= np.sqrt(2.)
    def eigen(p):
        vals, modes = eigh_tridiagonal(diag, p*off, lapack_driver="stev")
        c = modes[:, -1]
        return vals[-1], 2 * np.dot(c[1:] * c[:-1], off)
    def fun(p):
        return p + eigen(p)[0] / p - alpha
    p = brentq(fun, alpha*1.e-4, 2*alpha, xtol=1.e-15)
    lam, deriv = eigen(p)
    require(0 < p*deriv < 2*lam, "strict Mathieu test")
    speed = 2*p + deriv - alpha
    require(0 < speed < alpha, "bulk speed")
    return p, 1/speed - 1/alpha


def full_means(alpha, u, L, M):
    n = M+1
    A = np.diag(np.arange(n, dtype=float)**2)
    I = np.eye(n)
    off = np.full(M, u/2.)
    off[0] *= np.sqrt(2.)
    B = alpha*I + np.diag(off,1) + np.diag(off,-1)
    # Q(t,d) = t*t I + t B - A - d I, eigenvectors V normalized to unit norm.
    roots, vecs = eig(np.block([[0*I, I], [A, -B]]))
    require(max(abs(roots.imag)) < 1e-10, "real roots")
    roots = roots.real
    V = vecs[:n].real
    V = V/np.linalg.norm(V, axis=0)
    dV = np.empty_like(V)
    dt = np.empty(2*n)
    roots[np.argmin(abs(roots))] = 0.
    for j,t in enumerate(roots):
        v = V[:,j]
        Q = t*t*I + t*B - A
        Qt = 2*t*I + B
        require(np.linalg.norm(Q@v) < 1e-8, "angular residual")
        dt[j] = 1/(v @ Qt @ v)
        dV[:,j] = np.linalg.solve(Q + np.outer(v,v), (I - dt[j]*Qt)@v)
    # The zero root continues to a positive root under positive killing.
    sign = np.where(roots >= 0, 1., -1.)
    require(sum(sign) == 0, "root count")
    def surface(y):
        a = y-sign*L
        f = np.exp(a*roots)
        return V*f, (dV + V*(a*dt))*f
    right, dright = surface(L)
    left, dleft = surface(-L)
    center, dcenter = surface(0)
    mat = np.vstack((right,left))
    dmat = np.vstack((dright,dleft))
    rhs = np.eye(2*n)[:,[0,n]]
    coeff = np.linalg.solve(mat, rhs)
    dcoeff = np.linalg.solve(mat, -dmat@coeff)
    probs = center[0]@coeff
    joint = -dcenter[0]@coeff - center[0]@dcoeff
    require(min(probs)>0 and abs(sum(probs)-1)<1e-8, "splitting probabilities")
    mp, mm = joint/probs
    return probs[1], mm-mp


def run():
    print("Python", sys.version.split()[0], "NumPy", np.__version__, "SciPy", scipy.__version__)
    print("Regime       alpha      u      L      P(uphill)      Delta_L         tested        limit    grid.diff")
    for case in ("bulk", "low-drift", "low-u"):
        errors = []
        for h in (1, 2, 4, 8):
            if case == "bulk":
                alpha,u,L = 1.,1.5,12*h
            elif case == "low-drift":
                alpha,u,L = .125/h,1.,256*h*h
            else:
                alpha,u,L = 1.,.32/h,20*h
            p, B = bulk(alpha,u)
            _, first = full_means(alpha,u,L,12)
            prob, delta = full_means(alpha,u,L,22)
            require(delta>0, "comparison")
            if case == "bulk":
                val,target = delta/L,B
            elif case == "low-drift":
                w = u*u/2
                val,target = delta-L*B,(w-.75*w*w)/(1+w)**2
            else:
                val,target = (delta-L*B)/u**2,.5*(1+alpha/np.sqrt(alpha**2+4))
            errors.append(abs(val/target-1))
            print(f"{case:10s} {alpha:8.5f} {u:6.3f} {L:6d} {prob:14.5e} {delta:12.7g} {val:13.8g} {target:12.8g} {abs(delta-first):10.2e}")
            require(abs(delta-first)<1e-4, "angular refinement")
        require(errors[-1]<errors[0] and errors[-1]<.05, "convergence diagnostic")


if __name__ == "__main__":
    run()

