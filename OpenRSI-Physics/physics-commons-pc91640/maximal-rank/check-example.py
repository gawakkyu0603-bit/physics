"""Finite checks of the three-by-five example, not a proof of local minimality."""
from itertools import product
import numpy as np

def E(i,j):
    x=np.zeros((3,5),dtype=complex)
    x[i-1,j-1]=1
    return x

X=(2*E(1,1)+E(2,2))/np.sqrt(5)
B=(2*E(1,3)+E(2,4))/np.sqrt(5)
H=E(1,2)+E(1,4)+E(3,5)
assert np.allclose(X@B.T,0) and np.allclose(X@X.T,B@B.T)
assert np.linalg.matrix_rank(np.hstack((X,B,H)))==3
assert np.linalg.matrix_rank(np.vstack((X,B,H)))==5
def power(A,p):
    return np.sum(np.linalg.svd(A,compute_uv=False)**p)
count=0
for p in (1.1,1.25,1.5,1.7,1.8):
    q=power(X,p)
    for phase in (1,1j,-1,-1j):
        z=phase*(1/(6*q))**(1/(2-p))
        assert abs(np.linalg.det((X+z*H)[:,[0,1,4]])-2*z/5)<1e-14
        lower=abs(z)**p-3*q*abs(z)**2
        assert lower>1e-12
        for b,w in product((0,0.2,0.5,0.85,1), (1,1j,-1,-1j)):
            U=(np.sqrt(1-b)*X+w*np.sqrt(b)*B)*np.sqrt(1-3*abs(z)**2)
            Y=U+z*H
            assert abs(np.linalg.norm(Y)-1)<1e-14
            assert power(Y,p)-q>=lower-1e-14
            count+=1
print("Common row and column supports: 3 and 5")
print("Complex perturbations checked:",count)
