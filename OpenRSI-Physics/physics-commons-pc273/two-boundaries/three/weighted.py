"""Verify PC-273 using site weights. Requires NumPy and push.py with its imports."""
from fractions import Fraction as Q
from math import lcm
import numpy as np
from contact import GROUP, INDEX
from verify import (SITES, adj, check, coeff, dot, gram, linear, pd, real, times)
from push import I, I6, factor, matrix, outer, read, s, unit, verify

radius = Q(".116577")
local = Q(".0685")
weights = [Q(a,1000) for a in (160,160,160,95,160,90,90,160,160,160)]
d = 27


def chart(data, size):
    W = matrix(data,'W',(2,37,size,3))
    Y = matrix(data,'Y',(2,37,4,3,3))
    L = matrix(data,'L',(37,4))
    check(np.array_equal(Y,adj(Y)))
    B = gram(Y[:,1:])
    pd(B)
    v = dot(Y[:,1:],Y[:,:1])
    pd(B@B-v@v.T)
    return W,Y,L


def full_rank(W):
    X = W[:,0]
    R = times(adj(X),X)
    pd(real(R))
    # Adjugate of the 3 by 3 Hermitian matrix R.
    a = np.trace(R[0])
    R2 = times(R,R)
    b = (a*a-np.trace(R2[0]))//2
    P = R2-a*R
    P[0] += b*np.eye(3,dtype=object)
    M = times(P,R)
    det = M[0,0,0]
    check(det>0 and np.array_equal(real(M),det*I6))
    L = times(adj(X),W[:,1:])
    L += adj(L)
    pd(4*det**2*I-dot(L,times(times(P,L),P)))


def multiplier(Y,D,T):
    check(np.array_equal(D,adj(D)) and np.array_equal(T,adj(T)))
    pd(100*81*s*s*I-10000*gram(Y[:,1:]))
    check(25*gram(Y[:,:1])[0,0]<s*s)
    for k in (0,1):
        A,B = real(D[:,k]),real(T[:,k])
        pd(10*A-11*s*I6)
        pd(np.block([[100*A,100*s*I6],[100*s*I6,77*B]]))
    R = Y[:,:,2]+np.stack([-Y[1,:,3],Y[0,:,3]])
    J = dot(R,times(times(T[:,0],R),T[:,1]))
    check(625*J[0,0]<4*s**4)
    pd((2*32)**2*s**4*I-125**2*J[1:,1:])
    check(77*(Q(1,25)+Q(32,125))<23)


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
    r2,cap = data['r2'],data['cap']
    check(type(r2) is type(cap) is int and Q(r2,s)==radius**2)

    other = read('weighted-b')
    Wb,Yb,Lb = chart(other,10)
    C = matrix(other,'C',(2,10,2))
    Xb = matrix(other,'X',(10,3))
    check(type(other['s2']) is int and Q(other['s2'],s)==local**2)
    check(10**4*gram(Yb[:,:1])[0,0]<s*s)
    pd(99**2*s*s*I-100**2*gram(Yb[:,1:]))
    Xb = np.stack([Xb,np.zeros_like(Xb)])
    Vb = Wb.copy()
    Vb[:,0] -= Xb
    err = times(adj(Xb),Xb)
    err[0] -= s*s*np.eye(3,dtype=object)
    check(10**8*sum(t*t for t in err.flat)<s**4)
    cross = times(adj(Xb),Vb)
    check(10**8*sum(t*t for t in cross.flat)<s**4)

    check(sorted(INDEX)==[t for t in range(11) if t!=3])
    colors = [0]*11
    for k,x in enumerate(INDEX):
        colors[x] = GROUP[:k].count(GROUP[k])
    check(max(colors)<4)
    lin = times(F,adj(G))
    check(not lin[:,:,3].any() and not lin[:,:,:,3].any())
    for k in INDEX:
        for l in INDEX:
            if k!=l and colors[k]==colors[l]:
                check(not lin[:,:,k,l].any())
    b = C-np.array(SITES,dtype=object)[list(INDEX)].reshape(10,2,2).transpose(2,0,1)*s
    err = sum(abs(Q(x,s*s)-weights[k]*Q(y,s)) for k,j0 in enumerate(INDEX)
              for x,y in zip(lin[:,:,j0,j0].flat,b[:,k].flat))
    b2 = sum(weights[k]*Q(sum(x*x for x in b[:,k].flat),s*s) for k in range(10))
    bound = 2*sum(weights)*radius**2+b2-local**2/10+2*radius*err
    check(bound <= Q(cap,s))
    print("Chart hypotheses and scalar threshold passed. Threshold",cap,"/",s)
    return (W,Y,L,U,D,T,s,factor,r2),(Z,F,G,sigma),cap,(Wb,Yb,Lb,C,Vb)


def inner(W,Y,L,C,V):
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
    inv = [1/(10*w) for w in weights]
    q = lcm(*(v.denominator for v in inv))
    a = int(q*min(inv))
    extra = np.array([int(q*v)-a for v in inv],dtype=object)
    norm = np.trace(coeff(adj(V),V)[0],axis1=1,axis2=2)
    norm = a*(norm+(1001*s*s//1000)*unit)
    norm += np.trace(coeff(adj(W),W*extra[:,None])[0],axis1=1,axis2=2)
    den = 4*d*q*s**6
    M = (den//s**5)*dot(K,linear(Y))
    M -= (den//s**4)*dot(QW,LY)
    M -= q*gram(P)
    mult = den*(d+1)*local**2/(s*s*q)
    check(mult.denominator==1)
    M -= mult.numerator*np.outer(norm,unit)
    M -= (den//10**6)*np.outer(unit,unit)
    return M,den


if __name__=='__main__':
    base,aux,cap,near = inputs()
    verify('weighted-b',*inner(*near))
    verify('weighted-a',*outer(base,aux,cap))
    print("Both regions passed at the closed radius",radius)

