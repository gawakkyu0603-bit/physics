"""Sheared inner metric for PC-273. Requires NumPy."""
from fractions import Fraction as Q
import numpy as np
from contact import GROUP, INDEX
from verify import (SITES, adj, check, coeff, dot, gram, linear, pd, real, times)
from push import I, I6, factor, matrix, outer, read, s, unit, verify
from weighted import chart, full_rank, multiplier

radius = Q(".116621")
local = Q(".093")
d = 33
rates = np.array([
    [10787243920,6002122876],[1600452046,1600452046],[2183500688,2364209365],
    [1136059990,950575260],[1963643751,1752391237],[1161111522,901428007],
    [900158473,1085559988],[1601602566,1600979600],[2087426401,2417204393],
    [3988318347,2536656666]
],dtype=object)*Q(1,10**10)
weights = [min(row) for row in rates]


def inputs():
    data = read('weighted-a')
    W,Y,L = chart(data,11)
    full_rank(W)
    U = matrix(data,'U',(2,37,11,6))
    D,T = [matrix(data,k,(2,2,3,3)) for k in ('D','T')]
    multiplier(Y,D,T)
    sigma = matrix(data,'sigma',(37,))
    Z = matrix(data,'Z',(2,2,3,6))
    F,G = [matrix(data,k,(2,2,11,6)) for k in ('F','G')]
    check(data['scale']==s and data['factor']==factor)
    other = read('shear-b')
    Wb,Yb,Lb = chart(other,10)
    C = matrix(other,'C',(2,10,2))
    Xb = matrix(other,'X',(10,3))
    R = matrix(other,'R',(10,10))
    c,cap = other['c'],other['cap']
    check(type(c) is type(cap) is int and d==other['d'])
    check(type(other['s2']) is int and Q(other['s2'],s)==local**2)
    Ygram = gram(Yb)+gram(Yb[:,:,:2])
    check(50**2*Ygram[0,0]<2*s*s)
    pd(2*98**2*s*s*I-100**2*Ygram[1:,1:])
    Xb = np.stack([Xb,np.zeros_like(Xb)])
    Vb = Wb.copy()
    Vb[:,0] -= Xb
    err = times(adj(Xb),Xb)
    err[0] -= s*s*np.eye(3,dtype=object)
    check(10**8*sum(t*t for t in err.flat)<s**4)
    check(10**8*sum(t*t for t in times(adj(Xb),Vb).flat)<s**4)

    # diag(R^{-1}) < 10 w and a quadratic envelope for W^* R W.
    for k,w in enumerate(weights):
        M = np.zeros((11,11),dtype=object)
        M[:10,:10] = R
        M[10,k] = M[k,10] = s
        h = 10*w*s
        check(h.denominator==1)
        M[10,10] = h.numerator
        pd(M)
    M = np.eye(10,dtype=object)
    A = R.copy()
    for k in range(10):
        pivot = A[k,k]
        check(pivot>0)
        M[k] = M[k]*(Q(1)/pivot)
        A[k] = A[k]*(Q(1)/pivot)
        for j in range(10):
            if j!=k:
                M[j] -= M[k]*A[j,k]
                A[j] -= A[k]*A[j,k]
    check(np.array_equal(R@M,np.eye(10,dtype=object)) and all(M.flat))
    R = np.stack([R,np.zeros_like(R)])
    B0 = matrix(other,'B',(10,3))
    Xb = np.stack([B0,np.zeros_like(B0)])
    Vb = Wb.copy()
    Vb[:,0] -= Xb
    RX = times(R,Xb)
    pd((c-s//10000)*s*s*I6-real(times(adj(Xb),RX)))
    check(8*10**8*sum(t*t for t in times(adj(RX),Vb).flat)<s**6)
    squares = {k*k%11 for k in range(1,11)}
    H = np.ones((12,12),dtype=object)
    for i in range(11):
        for j in range(11):
            H[i+1,j+1] = 1 if (i-j)%11 in squares else -1
    signs = H[:,[0,1,2,3,4,5,9,6,8,10]]
    check(np.array_equal(signs.T@signs,12*np.eye(10,dtype=object)))
    r2 = radius**2*s
    check(r2.denominator==1)
    r2 = r2.numerator

    check(sorted(INDEX)==[t for t in range(11) if t!=3])
    check(not Z[:,:,:,3:].any())
    lin = times(F[:,:,:,:3],adj(G[:,:,:,:3]))
    check(not lin[:,:,3].any() and not lin[:,:,:,3].any())
    for a,k in enumerate(INDEX):
        for b,l in enumerate(INDEX):
            if a!=b:
                check(bool(lin[:,:,k,l].any() or lin[:,:,l,k].any())==(GROUP[a]==GROUP[b]))
                if GROUP[a]==GROUP[b]:
                    check(signs[:4,a]@signs[:4,b]==0)
    b = C-np.array(SITES,dtype=object)[list(INDEX)].reshape(10,2,2).transpose(2,0,1)*s
    err = sum(abs(Q(x,s*s)-rates[k,i]*Q(y,s)) for k,j0 in enumerate(INDEX)
              for i in (0,1) for x,y in zip(lin[:,i,j0,j0],b[:,k,i]))
    b2 = sum(rates[k,i]*Q(sum(x*x for x in b[:,k,i]),s*s)
             for k in range(10) for i in (0,1))
    bound = sum(rates.flat)*radius**2+b2-local**2/10+2*radius*err
    tail = Q(sum(x*x for x in F[:,:,:,3:].flat),s*s)
    tail += radius**2*Q(sum(x*x for x in G[:,:,:,3:].flat),s*s)
    check(bound <= Q(cap,s)+tail)
    print("Threshold slack in 10^-18 units",int(10**18*(Q(cap,s)+tail-bound)))
    print("Chart hypotheses and scalar threshold passed. Net cutoff",cap,"/",s)
    return (W,Y,L,U,D,T,s,factor,r2),(Z,F,G,sigma),cap,(Wb,Yb,Lb,C,Vb,R,c)


def inner(W,Y,L,C,V,R0,c0):
    QW = coeff(adj(W),W)
    (a,c),(b,f) = C.transpose(0,2,1)
    h = (a*a+b*b,c*c+f*f,a*c+b*f,a*f-b*c)
    K = np.stack([coeff(adj(W),W*g[:,None]) for g in h],axis=2)
    LY = np.zeros_like(QW)
    for k in range(4):
        LY += coeff(Y[:,:,k], np.stack([L[:,k,None,None]*np.eye(3,dtype=object),
                                        np.zeros((37,3,3),dtype=object)]))
    def left(x,y):
        return np.stack([x[:,None]*W[0]-y[:,None]*W[1],
                         x[:,None]*W[1]+y[:,None]*W[0]])
    AW,BW = left(a,b),left(c,f)
    R = Y[:,:,2]+np.stack([-Y[1,:,3],Y[0,:,3]])
    P = np.concatenate([2*coeff(AW,Y[:,:,0])+coeff(BW,adj(R)),
                        2*coeff(BW,Y[:,:,1])+coeff(AW,R)],axis=-1)
    norm = np.trace(coeff(adj(V),times(R0,V))[0],axis1=1,axis2=2)
    norm += c0*s*s*unit
    den = 4*d*s**6
    M = (den//s**5)*dot(K,linear(Y))
    M -= (den//s**4)*dot(QW,LY)
    M -= gram(P)
    mult = den*(d+1)*local**2/s**3
    check(mult.denominator==1)
    M -= mult.numerator*np.outer(norm,unit)
    M -= (den//10**6)*np.outer(unit,unit)
    return M,den


if __name__=='__main__':
    base,aux,cap,near = inputs()
    verify('shear-b',*inner(*near))
    verify('shear-a',*outer(base,aux,cap))
    print("Both regions passed at the closed radius",radius)





