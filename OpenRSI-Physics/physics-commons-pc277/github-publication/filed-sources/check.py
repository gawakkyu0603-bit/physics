# SPDX-License-Identifier: Apache-2.0
"""Independent construction from the four residues, plus perturbed dual diagnostics."""
import numpy as np
from scipy.linalg import eigh

rng = np.random.default_rng(277)
phases = (0.0, -0.25, 0.5, 0.25)

def basis(d,s):
    return np.exp(2j*np.pi*np.outer(np.arange(d),np.arange(d)+s)/d)/np.sqrt(d)

def projectors(u):
    return np.einsum("ja,ka->ajk",u,u.conj())

def hermitian_rand(d):
    z = rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    z = (z+z.conj().T)/2
    return z/np.max(abs(eigh(z,eigvals_only=True)))

def costs(meas,t):
    d = len(meas[t])
    prior=(t-1)%4
    after=(t+1)%4
    # Edges follow A0, B0^T, A1, B1^T. Only edge 1 carries a -1 shift.
    cols=[]
    for a in range(d):
        cols.append(sum((a-b-int(t==1))%d*meas[after][b]
                        +(b-a-int(prior==1))%d*meas[prior][b] for b in range(d)))
    return np.array(cols)

def opnorm(a):
    return np.linalg.norm(a,ord=2)

def jacobi(c,u):
    d=len(u)
    for _ in range(80):
        before=u.copy()
        for a in range(d):
            for b in range(a):
                cols=u[:,[a,b]]
                _,mix=eigh(cols.conj().T@(c[a]-c[b])@cols)
                for j in range(2):
                    if abs(mix[j,j])>0:
                        mix[:,j]*=np.conj(mix[j,j])/abs(mix[j,j])
                u[:,[a,b]]=cols@mix
        if np.linalg.norm(u-before)<1.e-12: break
    return u

for d in (2,3,4,8,9,11,16):
    meas=[projectors(basis(d,s)) for s in phases]
    coord=np.arange(d)
    h=1/(2*np.cos(np.pi*(coord[:,None]-coord[None,:])/(2*d)))
    np.fill_diagonal(h,0)
    lap=np.diag(h.sum(axis=1))-h
    ideal_y=np.diag(d-1.-h.sum(axis=1))
    gap=eigh(lap,eigvals_only=True)[1]
    assert gap>=d/2-1.e-12 and opnorm(lap)<=d*(d-1)
    err=0.
    for t,s in enumerate(phases):
        c=costs(meas,t)
        for a in range(d):
            chart=np.exp(2j*np.pi*(a+s)*coord/d)
            expected=(chart[:,None]*lap)*chart.conj()[None,:]
            err=max(err,opnorm(c[a]-ideal_y-expected))
    assert err<1.e-11
    print(f"d={d:2d}: all four cost lists, max residual {err:.2e}; true ideal gap {gap:.8f}")

for d in (3,9,13):
    vals = [projectors(basis(d,s)) for s in phases]
    c=costs(vals,0)
    eps=.124
    cp = c+np.array([eps*hermitian_rand(d) for a in range(d)])
    u=jacobi(cp,basis(d,0))
    proj=projectors(u)
    y=np.sum(cp@proj,axis=0)
    yerr=opnorm(y-y.conj().T)
    sym=(y+y.conj().T)/2
    spectra=np.linalg.eigvalsh(cp-sym)
    assert yerr<1.e-9 and np.max(abs(spectra[:,0]))<1.e-9 and min(spectra[:,1])>0
    leak=sum((1-np.trace(vals[0][a]@proj[a]).real) for a in range(d))
    assert np.sqrt(max(leak,0))<=4*eps/np.sqrt(d)
    print(f"d={d:2d}: epsilon={eps:.3f}, stationarity {yerr:.2e},"
          f" min second eigenvalue {min(spectra[:,1]):.8f}, sqrt leakage {np.sqrt(leak):.8f}")
