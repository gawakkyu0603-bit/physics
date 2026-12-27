"""Obstruction to retuning the threshold in shear.py."""
from fractions import Fraction as Q
import numpy as np
from verify import adj, check, times
from contact import INDEX, GROUP
from push import read
from push_upper import block, center, chart, grad, gram, ip, matrix, prod, sphere
from shear import rates, d

smax = Q(".09347")
rmax = Q(".1166243")
direction = [
    -44411949445,179836149048,-15382934990094,3357829848358,369849273573,
    -308906142577,-287733291529,453421469943,-13439266156068,-153871166399,
    -15590030958458,-1834081655034,2256356884490,-194254410962,-211970041392,
    -69196994071,366641175030,177854694172,687569511329,5462924563099,
    -98928212243,707959705830,1216748268740,336090456738,-212360578858,
    450967566155,336625650591,13813102432,4692505837360,-104103138491,
    421831710186,-271477533485,-5273094840363,-3921637122345,1124134888157
]


def inner(data, C):
    W,Y,L = chart(data,sphere(direction))
    V = W.copy()
    V[0] -= matrix(data,'B')
    A,B = [np.stack([np.diag(C[0,:,k]),np.diag(C[1,:,k])]) for k in (0,1)]
    X,Z = times(A,W),times(B,W)
    P = grad(X,Z,Y)
    value = ip(Y,prod(X,Z)-gram(W)[:,None]*L[:,None,None])-ip(P,P)/d
    R = matrix(data,'R')
    cost = Q(data['c'],10**12)+ip(V,R@V)
    value -= (d+1)*smax**2*cost
    check(cost>0 and value<0)
    print("Inner negative margin in 10^-14 units",int(-value*10**14))


def outer(data, C):
    u = sphere([0]*35)
    W,Y,L = chart(data,u)
    U = np.tensordot(matrix(data,'U'),u,axes=(1,0))
    sigma = u@matrix(data,'sigma')
    F,H,Z,D,T = [matrix(data,key) for key in ('F','G','Z','D','T')]
    F,H,Z = [a[:,:,:,:3] for a in (F,H,Z)]
    AB = center()
    b = C.copy()
    lin = times(F,adj(H))
    err = 0
    for m,j in enumerate(INDEX):
        b[:,m] -= AB[:,:,j,j]
        for k in (0,1):
            check(Q(".11652")**2<sum(x*x for x in b[:,m,k])<Q(".11653")**2)
            for l,h in enumerate(INDEX):
                if l!=m:
                    edge = lin[:,k,j,h].any() or lin[:,k,h,j].any()
                    check(bool(edge)==(GROUP[m]==GROUP[l]))
        err += sum(abs(x) for x in (lin[:,:,j,j]-rates[m]*b[:,m]).flat)
    check(not lin[:,:,3].any() and not lin[:,:,:,3].any())
    tau = sum(rates[j,k]*(rmax**2+sum(x*x for x in b[:,j,k]))
              for j in range(10) for k in range(2))
    tau -= smax**2/10+2*rmax*err
    X,Y0 = [times(AB[:,k],W) for k in (0,1)]
    J = times(F,adj(Z))
    P = grad(X,Y0,Y)-sigma**2*np.concatenate([J[:,0],J[:,1]],axis=-1)
    G = block(D)
    R = Y[:,2]+np.stack([-Y[1,3],Y[0,3]])
    G[:,:3,3:] = R*Q(1,2)
    G[:,3:,:3] = adj(R)*Q(1,2)
    J = P-times(U,G)
    aux = H+times(W,Z)
    cost = ip(gram(W),D.sum(axis=1))+sigma**2*ip(aux,aux)
    check(cost>0)
    value = ip(Y,prod(X,Y0)-gram(W)[:,None]*L[:,None,None])-rmax**2*cost
    value -= ip(P+J,U)+ip(times(J,block(T)),J)+sigma**2*(tau+ip(F,F))
    check(value<0)
    print("Outer negative margin in 10^-14 units",int(-value*10**14))


if __name__=='__main__':
    A,B = read('weighted-a'),read('shear-b')
    C = matrix(B,'C')
    inner(B,C)
    outer(A,C)
