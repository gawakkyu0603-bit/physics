"""Independent adversarial stress test of the PC-273 0.07892 certificate.
Search for unfavorable real directions and complex norm-bounded errors.
This auxiliary search is not the integer proof. Requires SciPy and NumPy.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.optimize import minimize
from interpolate import sites

rng=np.random.default_rng(27313)
path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
raw=json.loads((path/'frame.json').read_text())
D=raw['D']; delta=0.07892
X=np.array(raw['X'])/D
Y=(np.array(raw['Yre'])+1j*np.array(raw['Yim'])).reshape(32,4,3,3)/D
V=(np.array(raw['Vre'])+1j*np.array(raw['Vim'])).reshape(32,11,3)/D
x,y,b,c=np.array(sites).T
A=np.diag(x+1j*y)
B=np.diag(b+1j*c)
I=np.eye(3)
def adj(a):
    return np.swapaxes(a.conj(),-1,-2)
def prod(a,b):
    ab=adj(a)@b
    return np.array([adj(a)@a,adj(b)@b,(ab+adj(ab))/2,(ab-adj(ab))/(2j)])
H=prod(A,B)
def polar(X):
    u,s,vh=np.linalg.svd(X,full_matrices=False)
    return u@vh
def derivative(W1,W2,T):
    return np.array([2*W1@T[0]+W2@(T[2]-1j*T[3]),
                     2*W2@T[1]+W1@(T[2]+1j*T[3])])
def state(u):
    W=X+(u@V.reshape(32,-1)).reshape(11,3)
    q=adj(W)@W
    a=(u@Y.reshape(32,-1)).reshape(4,3,3)
    hp=np.trace(a@q,axis1=-2,axis2=-1).real/np.trace(q).real
    t=a-hp[:,None,None]*I
    dr=derivative(A@W,B@W,t)
    # The polar solves the two linear support problems exactly up to SVD precision.
    eig,basis=np.linalg.eigh(q)
    root=(basis*np.sqrt(eig))@adj(basis)
    right=np.linalg.solve(root,adj(W))
    E,F=-delta*polar(dr@root)@right
    return W,q,t,hp,E,F
def functional(x,full=False):
    norm=np.linalg.norm(x)
    u=x/norm
    W,q,t,hp,E,F=state(u)
    if full:
        val0=np.sum(np.trace(t@(adj(W)@prod(A+E,B+F)@W),axis1=-2,axis2=-1).real)
        for i in range(6):
            # Seek a worse actual value, including the pure error products.
            ew=derivative((A+E)@W,(B+F)@W,t)
            E,F=-delta*polar(ew@adj(W))
        K=prod(A+E,B+F)
        val=np.sum(np.trace(t@(adj(W)@K@W),axis1=-2,axis2=-1).real)
        assert max(np.linalg.norm(m,ord=2) for m in (E,F))<delta+1e-12
        return min(val,val0)
    K=prod(A+E,B+F)-prod(E,F)
    R=adj(W)@K@W
    val=np.sum(np.trace(t@R,axis1=-2,axis2=-1).real)
    scal=np.trace(R,axis1=-2,axis2=-1).real/np.trace(q).real
    grad=(Y.reshape(32,-1).conj()@(R-scal[:,None,None]*q).ravel()).real
    JW=np.sum((K@W-scal[:,None,None]*W)@t,axis=0)
    grad+=2*(V.reshape(32,-1).conj()@JW.ravel()).real
    return val,(grad-u*(u@grad))/norm

if __name__=='__main__':
    a,b=rng.normal(size=(2,32))
    h=1e-5
    assert abs((functional(a+h*b)[0]-functional(a-h*b)[0])/(2*h)-b@functional(a)[1])<1e-8
    points=[*np.eye(32),*-np.eye(32),*rng.normal(size=(128,32))]
    best=[]
    for v in points:
        ans=minimize(functional,v,jac=True,method='L-BFGS-B',
                     options=dict(maxiter=180,ftol=1e-13,gtol=1e-9))
        best.append((ans.fun,functional(ans.x,True)))
    print('Adversarial directions from',len(points),'starts.')
    print('Minimum linearized directional value observed',min(s for s,t in best))
    print('Minimum value including pure terms observed',min(t for s,t in best))
    print('Sampled quantities only. See interpolate.py for the universal tests.')
