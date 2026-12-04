"""Audit the pre-existing correlated two-pair example in its physical and Bell bases."""
import json
from itertools import product

import numpy as np

I = np.eye(4)
basis = I.T
singlet = (basis[1]-basis[2])/np.sqrt(2)
triplet = (basis[1]+basis[2])/np.sqrt(2)
max_vec = (basis[0]+basis[3])/np.sqrt(2)
outer = np.outer
kron = np.kron
P = outer(singlet,singlet)
Q = I-P
K = outer(singlet,triplet)
H = K+K.T
R = kron(K-K.T,K-K.T)
r = 3
eps = 1/256
Z = 4
tilt = Q+r*P
T = kron(tilt,tilt)
sigma = P/2+Q/6
omega = 3*P/4+Q/12
tau = kron(sigma,sigma)+eps*kron(H,H)
U = kron(K,K)+kron(K.T,K.T)
V = kron(K,K.T)+kron(K.T,K)
Omega = kron(omega,omega)+(eps/Z)*((r*r-1)/(2*np.log(r))*U+r*V)


def pt(matrix, m):
    size = 2*m
    order = list(range(2*size))
    for j in range(1,size,2):
        order[j],order[size+j] = order[size+j],order[j]
    return matrix.reshape([2]*(2*size)).transpose(order).reshape(matrix.shape)


def divided(values):
    x,y = np.broadcast_arrays(values[:,None],values[None,:])
    near = abs(x-y) < 1e-10
    return np.divide(np.log(x)-np.log(y),x-y,out=2/(x+y),where=~near)


def main():
    E = I-outer(max_vec,max_vec)
    S = I-2*P
    assert np.allclose(pt(P,1),I/2-outer(max_vec,max_vec))
    B = np.column_stack((basis[0],triplet,basis[3],singlet))
    G = kron(B,B)
    values = np.diag(G.T@T@G)
    density = G.T@Omega@G
    D1 = G @ (divided(values/Z)*density) @ G.T
    one_error = float(np.max(abs(D1-tau)))
    assert one_error < 1e-13
    assert np.linalg.eigvalsh(Omega)[0] > 0
    assert all(np.linalg.eigvalsh(sig)[0] > -1e-12 and np.linalg.eigvalsh(pt(sig,1))[0] > -1e-12
               for sig in (sigma+np.sqrt(eps)*H,sigma-np.sqrt(eps)*H))
    assert np.max(abs(tau-(kron(sigma+np.sqrt(eps)*H,sigma+np.sqrt(eps)*H)
                           +kron(sigma-np.sqrt(eps)*H,sigma-np.sqrt(eps)*H))/2)) < 1e-15
    for reduction in (np.trace(Omega.reshape((4,)*4),axis1=0,axis2=2),
                      np.trace(Omega.reshape((4,)*4),axis1=1,axis2=3)):
        assert np.allclose(reduction,omega) and abs(np.linalg.eigvalsh(pt(reduction,1))[0]+0.25)<1e-13
    assert np.linalg.norm(T@Omega-Omega@T) > 1e-3
    assert np.max(abs(kron(E,E)@pt(R,2)@kron(E,E))) < 1e-13
    d256 = divided(kron(values,values))*kron(density,density)
    RB = G.T@R@G
    slope = float(np.sum(d256*kron(RB,RB).T))
    log_r = np.log(r)
    formula = (4*eps**2/Z**2)*((np.sinh(log_r)/log_r)**2*(1+2*log_r/np.sinh(2*log_r))/2-1)
    assert abs(slope-formula)<1e-15 and slope>3.8e-7
    # Exact linear maps over complex matrices. Real basis elements also span the complexification.
    Vcols = np.column_stack((basis[1],basis[2],(basis[0]-basis[3])/np.sqrt(2)))
    face = [pt(outer(x,y),1) for x,y in product(Vcols.T,repeat=2)]
    odd = [(b-S@b@S)/2 for b in face]
    rank = lambda lst: int(np.linalg.matrix_rank(np.array(lst).reshape(len(lst),-1),tol=1e-10))
    ranks = [rank(odd),rank([P@x@Q for x in odd]),rank([Q@x@P for x in odd])]
    assert ranks == [3,3,3]
    print(json.dumps(dict(hilbert_dimension_per_pair=4, negativity=[0.25,0.25], local_complex_ranks=ranks,
                          min_eigenvalue_Omega=float(np.linalg.eigvalsh(Omega)[0]),
                          one_copy_derivative_residual=one_error, two_copy_direct_slope=slope,
                          formula_slope=float(formula), tested_measured_rains_in_nats=True),indent=2))

if __name__=="__main__":
    main()
