"""PC-91640. Complex three-by-seven example. Run with Python 3 and NumPy."""
import numpy as np

def E(i,j):
    z=np.zeros((3,7),dtype=complex)
    z[i-1,j-1]=1
    return z

X=(2*E(1,1)+E(2,2))/np.sqrt(5)
B=(2*E(1,3)+E(2,4))/np.sqrt(5)
U=(np.sqrt(3)*E(1,2)+np.sqrt(2)*E(2,5))/np.sqrt(5)
V=(7*E(1,4)+E(1,5))/10+E(2,6)/np.sqrt(2)

def squared(A):
    return float(np.vdot(A,A).real)

def f(A,p):
    return np.sum(np.linalg.svd(A,compute_uv=False)**p)

def generators(c):
    return [X,B,U,V+c*E(3,1)+E(3,7)]

def check():
    rng=np.random.default_rng(16156)
    assert np.allclose(X @ B.T,0) and np.allclose(X @ X.T,B @ B.T)
    assert np.max(abs(U[2:,2:]))==0 and U[0,1]!=0
    cases=0
    for c in (0,1,1j,1-2j):
        basis=generators(c)
        for z in (.15,.02j,-.025+.02j):
            H=X+z*basis[-1]
            assert abs(np.linalg.det(H[:,[0,1,6]])-2*z/5)<1e-14
            L=(X+z*U)[:2]
            assert abs(np.linalg.det(L @ L.conj().T)/squared(L)**2
                       -4/25-2*abs(z)**4/(25*(1+abs(z)**2)**2))<1e-14
        for _ in range(40):
            coeff=rng.normal(size=4)+1j*rng.normal(size=4)
            Y=sum(x*a for x,a in zip(coeff,basis))
            assert abs(squared(Y[2:])-(1+abs(c)**2)*squared(Y[2:,2:]))<1e-12
            cases+=1
    pair_count=0
    for c,d in ((1,1j),(1+2j,-1j),(0,0)):
        basis=[np.kron(H,G) for H in generators(c) for G in generators(d)]
        Xprod=basis[0]
        for _ in range(12):
            coeff=rng.normal(size=15)+1j*rng.normal(size=15)
            H=sum(x*a for x,a in zip(coeff,basis[1:]))
            H/=np.linalg.norm(H)
            assert abs(squared(H[6:])-(1+abs(c)**2)*squared(H[6:,14:]))<1e-12
            for p in (1.15,1.5,1.85):
                base=f(X,p)**2
                ratio=[]
                for t in (1e-2,1e-3,1e-4,1e-5):
                    A=(Xprod+t*H)/np.sqrt(1+t*t)
                    assert abs(squared(A)-1)<1e-13
                    gain=f(A,p)-base
                    assert gain>0
                    ratio.append(gain/squared(A[6:]))
                    pair_count+=1
                assert min(np.diff(ratio))>0
    print("Copy, support, quartic determinant and rank gain checks passed.")
    print("Single-factor tail identities:",cases)
    print("Joint perturbations checked:",pair_count)
    print("The normalized increase divided by the squared tail grew at each sampled step.")
if __name__=="__main__":
    check()
