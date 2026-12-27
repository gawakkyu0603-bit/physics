"""Finite-order radial optimization for PC-90991. Floating point diagnostics."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import sys
import time
import numpy as np
from numba import njit
from scipy.linalg import solve
from scipy.special import roots_jacobi


@njit
def roll(s, q, norms, parity):
    """Rotate the weighted orthogonal bases from low to high angular frequency."""
    d = len(s)-1
    answer = np.empty_like(q)
    tmp = np.empty_like(s)
    ell = parity
    for k in range(d, -1, -1):
        for i in range(d+1):
            answer[k, i] = q[k, i] * norms[k]
            tmp[i] = q[0, i]
        for j in range(k):
            a, b = 0., 0.
            for i in range(d+1):
                a += s[i] * tmp[i] * q[j, i]
                b += s[i] * tmp[i] * q[j+1, i]
            rho = np.hypot(a, b)
            c, t = a / rho, b / rho
            for i in range(d+1):
                old = q[j, i]
                tmp[i] = q[j+1, i]
                q[j, i] = c*old + t*tmp[i]
                q[j+1, i] = -t*old + c*tmp[i]
            norms[j] *= rho * ((2*j+ell+1)*(2*j+ell+2))/((j+ell+1)*(j+ell+2))
        ell += 2
    return answer


@njit
def schur(q, dq, b, db, w):
    """Exact formulas for second variation with the modal minimizers relaxed."""
    m = len(w)
    hmm = np.zeros((m,m))
    hmt = np.zeros((m,m))
    htt = np.zeros((m,m))
    for i in range(m):
        for j in range(m):
            P = Px = Py = Pxy = 0.
            X = Y = Z = 0.
            for k in range(m-1):
                P += b[i,k] * b[j,k]
                Px += db[i,k] * b[j,k]
                Py += b[i,k] * db[j,k]
                Pxy += db[i,k] * db[j,k]
                u = q[i,k+1]
                v = q[j,k+1]
                ut = dq[i,k+1]
                vt = dq[j,k+1]
                X += u*v*P
                Y += u*(vt*P+v*Py)
                Z += ut*vt*P + ut*v*Py + u*vt*Px + u*v*Pxy
            hmm[i,j] = -2*X
            hmt[i,j] = -2*Y*w[j]
            htt[i,j] = -2*Z*w[i]*w[j]
    return hmm,hmt,htt


def radial(n, u, w, want_hessian=True):
    m = len(w)
    a = n % 2
    s = np.cos(u/2)**2
    if a == 0:
        s[-1] = 0.
    freq = np.arange(m)+a/2
    angles = np.outer(u, freq)
    Z = np.cos(angles)
    Q,R = np.linalg.qr(np.sqrt(w)[:,None]*Z)
    coeff = np.ones(m)
    for j in range(1,m):
        coeff[j] = coeff[j-1] * (2*j+a)*(2*j+a-1)/(4*j*(j+a))
    coeff *= 2.**(1-a)
    if a == 0:
        coeff[0] = 1.
    norm = coeff * np.abs(R.diagonal())
    Q = np.ascontiguousarray(np.sign(R.diagonal())[:,None] * Q.T)
    raw = roll(s,Q,norm,a).T / np.sqrt(w)[:,None]
    A = raw*np.sqrt(2.)
    if a == 0:
        A[:,-1] = raw[:,-1]
    vals = (A*A).sum(axis=1)
    value = w@vals
    if not want_hessian:
        return value, A, vals
    # Differentiation of angular polynomials interpolated at the current nodes.
    D = solve(Z.T,(-np.sin(angles)*freq).T).T
    E = solve(Z.T,(-Z*freq**2).T).T
    DA = D@A
    dvals = 2*(A*DA).sum(axis=1)
    ddvals = 2*((A*(E@A)).sum(axis=1)+(DA*DA).sum(axis=1))
    k = np.arange(m-1)
    B = raw[:,:-1] - raw[:,1:]*((k+1)/(n-k))
    B /= np.sqrt(w@(B*B))
    hmm,hmt,htt = schur(np.ascontiguousarray(A), np.ascontiguousarray(DA),
                        np.ascontiguousarray(B), np.ascontiguousarray(D@B), w)
    hmt += np.diag(dvals)
    htt += np.diag(w*ddvals)
    # Use independent masses w[1:] and only the interior angles.
    sl = slice(1,m-1+a)
    hmm = hmm[1:,1:] - hmm[1:,:1]-hmm[:1,1:]+hmm[0,0]
    hmt = hmt[1:,sl] - hmt[:1,sl]
    G = np.r_[vals[1:]-vals[0], w[sl]*dvals[sl]]
    H = np.block([[hmm,hmt],[hmt.T,htt[sl,sl]]])
    return value, G, H


def seed(n):
    d = n//2
    a = n%2
    b = 1-a
    if d-b:
        x, l = roots_jacobi(d-b,0,b)
        s = (1+x[::-1])/2
        l = l[::-1]/(2**(1+b)*s**b)
    else:
        s, l = np.empty(0), np.empty(0)
    if b:
        s, l = np.r_[s,0.], np.r_[l,1./d**2]
    t = .65/np.sqrt(n)
    w = t*l/(1-s)
    if w.sum() > .72:
        w *= .72/w.sum()
    return np.r_[0.,np.arccos(2*s-1)],np.r_[1.-w.sum(),w]


def optimize(n, start=None, steps=14, verbose=True):
    u,w = seed(n) if start is None else start
    m = len(w)
    sl = slice(1,m-1+n%2)
    for step in range(steps):
        tic = time.perf_counter()
        v,G,H = radial(n,u,w)
        scale = np.sqrt(np.abs(H.diagonal()))
        U = H/scale[:,None]/scale
        try:
            dz = solve(-U,G/scale,assume_a='pos')/scale
        except Exception:
            lam = np.linalg.eigvalsh(U)[-1]
            dz = solve((lam+.1)*np.eye(len(G))-U,G/scale,assume_a='pos')/scale
        dw = np.r_[-dz[:m-1].sum(),dz[:m-1]]
        du = np.zeros_like(u)
        du[sl] = dz[m-1:]
        if verbose:
            print(n,step,round(n*(v-2),12),'|g|',max(abs(G)), 'relw',max(abs(dw/w)),
                  'relangle',max(abs(du))*n,'seconds',round(time.perf_counter()-tic,3),flush=True)
        if max(abs(G))<2e-10 or (max(abs(G))<1e-6 and n>=500):
            break
        t = 1.
        while t>1e-7:
            w2,u2 = w+t*dw,u+t*du
            if (min(w2)>0 and min(np.diff(u2))>0 and u2[-1]<=np.pi):
                v2=radial(n,u2,w2,False)[0]
                if v2>=v+.01*t*(G@dz)-3e-13 or max(abs(G))<1e-4:
                    break
            t *= .5
        if t<=1e-7:
            break
        w,u=w2,u2
    return u,w


if __name__=="__main__":
    for n in map(int,sys.argv[1:]):
        optimize(n)
